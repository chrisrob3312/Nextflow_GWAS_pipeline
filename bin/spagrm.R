# ============================================================================
# spagrm.R: SPAGRM, the survival traits' total-dose test with relatives kept (SURVIVAL_RELATEDNESS=spagrm, 2 Dec 2026)
# ============================================================================
# Sourced by bin/tractor_genesis_adapter.R; also by tests/test_tractor_model.R and tests/sim/sim_spagrm.R.
# SPAGRM (Xu et al., Nat Commun 2025, "SPAGRM: effectively controlling for sample relatedness in large-scale genome-wide
# association studies of longitudinal traits", PMID 39915470) is run through the R package GRAB (Wenjian Bi's group;
# GPL (>= 2); conda-forge r-grab, envs/gwas-r.yml), through its exported functions only. Nothing of GRAB is copied
# here: what this file adds is the plumbing between the pipeline's objects and GRAB's file-based interface.
#   spagrm_available()                         GRAB installed? (its version, or NA)
#   spagrm_sparse_grm(grm, ids, cutoff)        the sparse GRM GRAB reads (ID1 ID2 Value): every sample's diagonal, and
#                                              each pair of analysed samples whose GRM value is above cutoff
#   spagrm_families(sg)                        the related pairs and the families (connected components) of a sparse GRM
#   spagrm_pairs_missing(sg, ibd)              the related pairs of a sparse GRM without a pairwise IBD row
#   read_spagrm_ibd(file)                      a pairwise IBD table ID1 ID2 pa pb pc (pa = P(IBD 2), pb = P(IBD 1),
#                                              pc = P(IBD 0), as GRAB::getPairwiseIBD writes it), checked
#   spagrm_ibd_from_plink(prefix, sg, samples) the related pairs' IBD probabilities by GRAB::getPairwiseIBD on PLINK hard
#                                              calls (the handoff bundle's genotypes/cohort.hardcall.maf01), thinned to
#                                              at most n_markers autosomal markers with MAF > min_maf
#   spagrm_null(resid, ids, sg, ibd)           GRAB::SPAGRM.NullModel on a null model's residuals
#   write_plink_bed(G, prefix, ids, snp_ids)   a PLINK 1 binary fileset (SNP-major) of ALT counts 0 / 1 / 2 / NA
#   spagrm_test(obj, G, ids, cutoff)           GRAB::GRAB.Marker on G (variants x samples): z and p per variant
#   spagrm_apply(dt, ch, ancestries, obj, ids, cutoff)   a chunk's result rows with P_TOTAL from SPAGRM
# ============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

# The smallest minor allele frequency GRAB's marker test accepts with SPAGRM.NullModel's default MAF grid (its
# checkControl.Marker.SPAGRM refuses min_maf_marker <= min(MAF_interval) = 1e-4): a variant below it gets no p
SPAGRM_MIN_MAF <- 1.01e-4

spagrm_available <- function() requireNamespace("GRAB", quietly = TRUE)
spagrm_version <- function() if (spagrm_available()) as.character(utils::packageVersion("GRAB")) else NA_character_

# spagrm_sparse_grm(grm, ids, cutoff): the sparse GRM of the analysed samples, as GRAB's getSparseGRM writes it: a row
# per sample (its diagonal, 1 + F) and a row per pair whose GRM value (2 x kinship) is above cutoff (GRAB's default
# relatednessCutoff, 0.05: kinship 0.025, about 4th degree). Diagonal rows first, then each pair with ID1 the later and
# ID2 the earlier sample in ids: the order GRAB's family graph and block GRM (make.block.GRM) expect, as the lower
# triangle getSparseGRM writes. Pairs at or below the cutoff, negative estimates among them, are treated as unrelated.
spagrm_sparse_grm <- function(grm, ids, cutoff = 0.05) {
    ids <- as.character(ids)
    miss <- setdiff(ids, rownames(grm))
    if (length(miss)) stop(length(miss), " analysed sample(s) are not in the GRM, e.g. ", paste(head(miss, 3), collapse = ", "))
    K <- as.matrix(grm[ids, ids, drop = FALSE])
    if (anyNA(K)) stop("the GRM has NA values among the analysed samples")
    up <- which(upper.tri(K) & K > cutoff, arr.ind = TRUE)
    up <- up[order(up[, 2], up[, 1]), , drop = FALSE]
    data.table::data.table(ID1 = c(ids, ids[up[, 2]]), ID2 = c(ids, ids[up[, 1]]), Value = c(unname(diag(K)), K[up]))
}

# spagrm_families(sg): list(n_pairs, n_related, n_families, sizes = named counts of family sizes, family = a family
# number per related sample). A family is a connected component of the related pairs (union-find; no igraph needed).
spagrm_families <- function(sg) {
    pr <- sg[sg$ID1 != sg$ID2, , drop = FALSE]
    ids <- unique(c(pr$ID1, pr$ID2))
    if (!length(ids)) return(list(n_pairs = 0L, n_related = 0L, n_families = 0L, sizes = integer(), family = integer()))
    uf <- seq_along(ids)
    root <- function(i) { while (uf[i] != i) i <- uf[i]; i }
    a <- match(pr$ID1, ids); b <- match(pr$ID2, ids)
    for (k in seq_along(a)) { r1 <- root(a[k]); r2 <- root(b[k]); if (r1 != r2) uf[max(r1, r2)] <- min(r1, r2) }
    fam <- vapply(seq_along(ids), root, 0L)
    fam <- setNames(match(fam, unique(fam)), ids)
    sz <- table(table(fam))
    list(n_pairs = nrow(pr), n_related = length(ids), n_families = length(unique(fam)), sizes = setNames(as.integer(sz), names(sz)), family = fam)
}
spagrm_family_line <- function(f) if (f$n_pairs == 0) "no pair above the cutoff: no relatives among the analysed samples" else
    sprintf("%d related pair(s) among %d samples in %d famil%s (size: %s)", f$n_pairs, f$n_related, f$n_families, if (f$n_families == 1) "y" else "ies",
            paste0(names(f$sizes), " x", f$sizes, collapse = ", "))

# spagrm_pairs_missing(sg, ibd): the related pairs of the sparse GRM (either order) with no row in the IBD table
spagrm_pairs_missing <- function(sg, ibd) {
    pr <- sg[sg$ID1 != sg$ID2, , drop = FALSE]
    if (!nrow(pr)) return(character())
    have <- c(paste(ibd$ID1, ibd$ID2, sep = "|"), paste(ibd$ID2, ibd$ID1, sep = "|"))
    key <- paste(pr$ID1, pr$ID2, sep = "|")
    key[!key %in% have]
}

# read_spagrm_ibd(file): ID1 ID2 pa pb pc, each probability in [0, 1] and pa + pb + pc = 1 (to 1e-4)
read_spagrm_ibd <- function(file) {
    if (!file.exists(file)) stop("pairwise IBD table ", file, " does not exist")
    x <- data.table::fread(file, colClasses = list(character = c("ID1", "ID2")))
    need <- c("ID1", "ID2", "pa", "pb", "pc")
    if (!all(need %in% names(x))) stop(basename(file), " needs the columns ", paste(need, collapse = " "), " (GRAB::getPairwiseIBD's layout)")
    x <- x[, need, with = FALSE]
    for (p in c("pa", "pb", "pc")) data.table::set(x, j = p, value = as.numeric(x[[p]]))
    bad <- which(!stats::complete.cases(x) | x$pa < -1e-8 | x$pb < -1e-8 | x$pc < -1e-8 | abs(x$pa + x$pb + x$pc - 1) > 1e-4)
    if (length(bad)) stop(basename(file), ": row ", bad[1], " (", x$ID1[bad[1]], " / ", x$ID2[bad[1]], ") is not a set of IBD probabilities (pa + pb + pc = 1)")
    x
}

# write_plink_bed(G, prefix, ids, snp_ids, chr, pos): G variants x samples, ALT counts 0 / 1 / 2 or NA. SNP-major PLINK
# 1 .bed (magic 0x6c 0x1b 0x01; two bits per sample, the first sample in the lowest bits: 00 two copies of A1, 10 one,
# 11 none, 01 missing); the .bim's A1 (column 5) is the ALT allele ("G"), A2 the REF ("A"), so GRAB reads it with
# AlleleOrder = "alt-first" and counts ALT; the .fam's FID = IID = ids.
write_plink_bed <- function(G, prefix, ids, snp_ids, chr = "1", pos = NULL) {
    G <- as.matrix(G); m <- nrow(G); n <- ncol(G)
    if (length(ids) != n || length(snp_ids) != m) stop("write_plink_bed: ", n, " samples / ", m, " variants, but ", length(ids), " ids / ", length(snp_ids), " variant ids")
    if (any(!is.na(G) & !G %in% 0:2)) stop("write_plink_bed: genotypes must be ALT counts 0, 1, 2 or NA (hard calls)")
    tg <- t(G)
    code <- matrix(1L, n, m)
    code[!is.na(tg) & tg == 2] <- 0L
    code[!is.na(tg) & tg == 1] <- 2L
    code[!is.na(tg) & tg == 0] <- 3L
    n4 <- 4L * ceiling(n / 4)
    if (n4 > n) code <- rbind(code, matrix(0L, n4 - n, m))
    a <- array(code, c(4L, n4 / 4L, m))
    bytes <- a[1, , , drop = TRUE] + 4L * a[2, , , drop = TRUE] + 16L * a[3, , , drop = TRUE] + 64L * a[4, , , drop = TRUE]
    con <- file(paste0(prefix, ".bed"), "wb")
    writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con); writeBin(as.raw(as.vector(bytes)), con); close(con)
    data.table::fwrite(data.table::data.table(chr, snp_ids, 0L, if (is.null(pos)) seq_len(m) else pos, "G", "A"),
                       paste0(prefix, ".bim"), sep = "\t", col.names = FALSE)
    data.table::fwrite(data.table::data.table(ids, ids, 0L, 0L, 0L, -9L), paste0(prefix, ".fam"), sep = "\t", col.names = FALSE)
    invisible(prefix)
}

# A temporary directory unique to this process (forked workers share tempdir() and the C library's random state)
.spagrm_tmp <- function(what) { d <- tempfile(paste0("spagrm_", what, "_", Sys.getpid(), "_")); dir.create(d, recursive = TRUE); d }

# .grab_quiet(expr): GRAB's progress lines (message() and its C++ output) kept out of the task log; the messages
# returned with the value as attribute "log"
.grab_quiet <- function(expr) {
    msgs <- character(); val <- NULL
    utils::capture.output(val <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, trimws(conditionMessage(m))); invokeRestart("muffleMessage") }), type = "output")
    if (!is.null(val)) attr(val, "log") <- msgs
    val
}

# spagrm_ibd_from_plink(prefix, sg, samples, n_markers, min_maf): the pairwise IBD probabilities of the sparse GRM's
# related pairs, estimated by GRAB::getPairwiseIBD (the method's own estimator) from PLINK hard calls. getPairwiseIBD
# reads every marker its frequency file lists above minMafIBD and recommends 10,000 - 100,000 of them, so a fileset
# of at most n_markers autosomal markers, evenly spaced over the bundle's .bim, MAF > min_maf among the analysed
# samples, is written for the related samples first (with their frequencies among the analysed samples, the .frq
# getPairwiseIBD reads). Value: data.table ID1 ID2 pa pb pc, attribute "markers" (how many were used).
spagrm_ibd_from_plink <- function(prefix, sg, samples, n_markers = 50000L, min_maf = 0.01) {
    pr <- sg[sg$ID1 != sg$ID2, , drop = FALSE]
    empty <- data.table::data.table(ID1 = character(), ID2 = character(), pa = numeric(), pb = numeric(), pc = numeric())
    if (!nrow(pr)) return(structure(empty, markers = 0L))
    for (ext in c(".bed", ".bim", ".fam")) if (!file.exists(paste0(prefix, ext))) stop("--spagrm_plink: ", prefix, ext, " does not exist")
    related <- unique(c(pr$ID1, pr$ID2))
    fam <- data.table::fread(paste0(prefix, ".fam"), header = FALSE, colClasses = list(character = c("V1", "V2")))
    miss <- setdiff(related, fam$V2)
    if (length(miss)) stop(length(miss), " related sample(s) are not in ", basename(prefix), ".fam, e.g. ", paste(head(miss, 3), collapse = ", "))
    bim <- data.table::fread(paste0(prefix, ".bim"), header = FALSE, select = 1:2, colClasses = list(character = c("V1", "V2")))
    auto <- which(sub("^chr", "", bim$V1, ignore.case = TRUE) %in% as.character(1:22))
    if (!length(auto)) stop(basename(prefix), ".bim has no autosomal marker")
    cand <- auto[unique(round(seq(1, length(auto), length.out = min(length(auto), 2L * n_markers))))]
    td <- .spagrm_tmp("ibd"); on.exit(unlink(td, recursive = TRUE), add = TRUE)
    inc <- file.path(td, "candidates.txt"); writeLines(bim$V2[cand], inc)
    bed <- paste0(prefix, ".bed")
    info <- .grab_quiet(GRAB::GRAB.getGenoInfo(bed, SampleIDs = intersect(as.character(samples), fam$V2),
                                               control = list(IDsToIncludeFile = inc, AlleleOrder = "alt-first")))
    maf <- pmin(info$altFreq, 1 - info$altFreq)
    ok <- which(!is.na(maf) & maf > min_maf & info$missingRate < 0.1)
    if (!length(ok)) stop("no autosomal marker of ", basename(prefix), " with MAF > ", min_maf, " among the analysed samples")
    ok <- ok[unique(round(seq(1, length(ok), length.out = min(length(ok), n_markers))))]
    writeLines(info$ID[ok], inc)
    gl <- .grab_quiet(GRAB::GRAB.ReadGeno(bed, SampleIDs = related, control = list(IDsToIncludeFile = inc, AlleleOrder = "alt-first")))
    gm <- gl$GenoMat[related, info$ID[ok], drop = FALSE]
    thin <- file.path(td, "related")
    write_plink_bed(t(gm), thin, related, colnames(gm))
    data.table::fwrite(data.table::data.table(CHR = 1L, SNP = colnames(gm), A1 = "G", A2 = "A", MAF = maf[ok], NCHROBS = 2L * length(samples)),
                       paste0(thin, ".frq"), sep = "\t")
    sgf <- file.path(td, "sparse_grm.tsv"); out <- file.path(td, "pairwise_ibd.tsv")
    data.table::fwrite(sg[sg$ID1 %in% related & sg$ID2 %in% related, ], sgf, sep = "\t")
    w <- character()
    withCallingHandlers(.grab_quiet(GRAB::getPairwiseIBD(thin, sgf, out, frqFile = paste0(thin, ".frq"), tempDir = td, minMafIBD = min_maf)),
                        warning = function(cond) { w <<- c(w, trimws(conditionMessage(cond))); invokeRestart("muffleWarning") })
    ibd <- read_spagrm_ibd(out)
    structure(ibd, markers = length(ok), warnings = w)
}

# spagrm_null(resid, ids, sg, ibd, control): GRAB::SPAGRM.NullModel on the residuals of the null model (here the Cox
# model's martingale residuals), the sparse GRM and the pairwise IBD of the analysed samples. Control: GRAB's defaults
# except ControlOutlier = FALSE (GRAB's own example; "set FALSE for higher accuracy"): every family with a residual
# beyond Tukey's fences (1.5 IQR) gets its exact genotype distribution, without capping those at 5 % of the samples
# (with 10 - 30 % events nearly every event is beyond the upper fence: a 5 % cap would push most of them back to the
# normal approximation).
spagrm_null <- function(resid, ids, sg, ibd, control = list(ControlOutlier = FALSE)) {
    if (length(resid) != length(ids)) stop("spagrm_null: ", length(resid), " residuals for ", length(ids), " samples")
    if (length(m <- spagrm_pairs_missing(sg, ibd))) stop(length(m), " related pair(s) of the sparse GRM have no pairwise IBD row, e.g. ", m[1])
    td <- .spagrm_tmp("null"); on.exit(unlink(td, recursive = TRUE), add = TRUE)
    sgf <- file.path(td, "sparse_grm.tsv"); ibdf <- file.path(td, "pairwise_ibd.tsv")
    data.table::fwrite(sg[sg$ID1 %in% ids & sg$ID2 %in% ids, ], sgf, sep = "\t")
    data.table::fwrite(ibd[ibd$ID1 %in% ids & ibd$ID2 %in% ids, c("ID1", "ID2", "pa", "pb", "pc")], ibdf, sep = "\t")
    .grab_quiet(GRAB::SPAGRM.NullModel(data.frame(SubjID = as.character(ids), Resid = as.numeric(resid)), sgf, ibdf, control = control))
}

# spagrm_test(obj, G, ids, cutoff): GRAB's SPAGRM marker test of each row of G (variants x samples, ALT counts, columns
# in the order of ids; NA = missing, imputed by GRAB with the mean). cutoff: |z| from which GRAB's saddlepoint replaces
# its normal approximation (SPA_Cutoff; Inf = the normal approximation throughout). GRAB's own marker filters are
# opened (every variant the adapter passes it has passed MAC_MIN; a missing rate up to 0.5, its maximum); a variant
# below SPAGRM_MIN_MAF gets NA. Value: list(z, p): GRAB's zScore and Pvalue per row of G (NA where it gave none).
spagrm_test <- function(obj, G, ids, cutoff = 2) {
    G <- as.matrix(G)
    if (!nrow(G)) return(list(z = numeric(), p = numeric()))
    td <- .spagrm_tmp("marker"); on.exit(unlink(td, recursive = TRUE), add = TRUE)
    pre <- file.path(td, "chunk"); vid <- paste0("v", seq_len(nrow(G)))
    write_plink_bed(G, pre, as.character(ids), vid)
    out <- file.path(td, "spagrm.txt")
    ctrl <- list(AlleleOrder = "alt-first", impute_method = "mean", missing_cutoff = 0.5, min_maf_marker = SPAGRM_MIN_MAF,
                 min_mac_marker = 0, nMarkersEachChunk = 10000L, omp_num_threads = 1L,
                 SPA_Cutoff = if (is.finite(cutoff)) cutoff else 1e300)
    .grab_quiet(GRAB::GRAB.Marker(obj, paste0(pre, ".bed"), out, control = ctrl))
    res <- data.table::fread(out, colClasses = list(character = "Marker"))
    k <- match(vid, res$Marker)
    list(z = as.numeric(res$zScore[k]), p = as.numeric(res$Pvalue[k]))
}

# spagrm_apply(dt, ch, ancestries, obj, ids, cutoff): a chunk's result rows (test_chunk's dt, the same variants as ch,
# in order) with P_TOTAL from SPAGRM for every variant whose total-dose test ran (BETA_TOTAL not NA): the total dose
# (the sum of the ancestry doses: hard calls, 0 / 1 / 2) through spagrm_test; SE_P_TOTAL recomputed from it (decision
# SP-4: the SE that agrees with the reported p). P_TOTAL_NORMAL, BETA_TOTAL and SE_TOTAL stay the Cox model's (they
# ignore the relatedness). Value: list(dt, z, n_spa (|z| >= cutoff: p from the saddlepoint), na = the rows whose test
# ran but SPAGRM gave no p).
spagrm_apply <- function(dt, ch, ancestries, obj, ids, cutoff = 2) {
    out <- list(dt = dt, z = rep(NA_real_, nrow(dt)), n_spa = 0L, na = integer())
    if (!nrow(dt)) return(out)
    G <- Reduce(`+`, lapply(ancestries, function(a) { x <- ch$dosage[[a]]; storage.mode(x) <- "double"; x }))
    if (nrow(G) != nrow(dt)) stop("spagrm_apply: ", nrow(G), " variants in the chunk, ", nrow(dt), " result rows")
    run <- which(!is.na(dt$BETA_TOTAL))
    p <- rep(NA_real_, nrow(dt)); z <- p
    if (length(run)) { s <- spagrm_test(obj, G[run, , drop = FALSE], ids, cutoff); p[run] <- s$p; z[run] <- s$z }
    data.table::set(dt, j = "P_TOTAL", value = p)
    if ("SE_P_TOTAL" %in% names(dt)) data.table::set(dt, j = "SE_P_TOTAL", value = se_from_p(dt$BETA_TOTAL, p, dt$SE_TOTAL))
    out$dt <- dt; out$z <- z
    out$n_spa <- sum(!is.na(p) & !is.na(z) & abs(z) >= cutoff)
    out$na <- run[is.na(p[run])]
    out
}
