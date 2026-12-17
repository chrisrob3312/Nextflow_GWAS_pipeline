# simstudy/lib/dataset.R: the simulated dataset of one cell x replicate block (INTERFACES.md section 1)
# One folder: <run>/data/<cell_id>/b<BBB>/ with
#   dataset.meta.tsv  samples.tsv  variants.tsv  truth.tsv  kinship.tsv  pheno.tsv.gz
#   hap_true.bin  hap_obs.bin  [hapdose_obs.bin]  _DONE
# Haplotype files: raw bytes, no header, exactly n * 2 * m of them, in the order of an R array dim c(n, 2, m):
# for variant j (row j of variants.tsv), n bytes of haplotype 1 (samples in samples.tsv order) then n of haplotype 2.
# hap_*.bin byte = allele (0 REF, 1 ALT) + 2 * (background - 1), background in 1..K: one byte holds the allele AND its
# local ancestry, a block of variants is one seek + one readBin, and nothing needs a package.
# hapdose_obs.bin byte = round(250 * P(ALT on that haplotype)), 0..250 (only when dosage noise > 0).

SS_DATASET_FILES <- c("dataset.meta.tsv", "samples.tsv", "variants.tsv", "truth.tsv", "kinship.tsv", "pheno.tsv.gz", "hap_true.bin", "hap_obs.bin")
SS_META_REQUIRED <- c("format_version", "cell_id", "block", "seed", "n", "m", "K", "anc_labels", "groups", "reps", "traits",
                      "covariates", "dosage_noise", "la_error", "generator")
SS_SAMPLE_COLS <- c("iid", "fid", "pid", "mid", "sex", "group", "in_family", "fam_type")      # + q_<k>, qhat_<k>, covariates
SS_VARIANT_COLS <- c("variant_id", "chr", "pos", "set")                                        # + af_<k>, af_obs
SS_TRUTH_COLS <- c("trait", "variant_id", "k", "beta", "pattern")
SS_KINSHIP_COLS <- c("i", "j", "kinship", "ibd1", "ibd2")

# --- writing (the simulator) -------------------------------------------------------------------------------------------
ss_hap_encode <- function(allele, anc) as.raw(as.integer(allele) + 2L * (as.integer(anc) - 1L))
# con <- ss_hap_open(path); ss_hap_append(con, al1, al2, an1, an2) for successive variant blocks (n x B matrices each:
# allele 0/1 and background 1..K of haplotype 1 and 2); ss_hap_close(con) renames the finished file into place.
ss_hap_open <- function(path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(path, ".tmp", Sys.getpid())
    list(path = path, tmp = tmp, con = file(tmp, "wb"))
}
.ss_interleave <- function(h1, h2) {            # two n x B matrices -> raw vector in dim c(n, 2, B) order
    n <- nrow(h1); B <- ncol(h1); a <- array(as.raw(0), c(n, 2L, B)); a[, 1L, ] <- h1; a[, 2L, ] <- h2; as.vector(a)
}
ss_hap_append <- function(h, al1, al2, an1, an2) {
    al1 <- as.matrix(al1); if (!identical(dim(al1), dim(as.matrix(al2))) || !identical(dim(al1), dim(as.matrix(an1))) || !identical(dim(al1), dim(as.matrix(an2))))
        ss_stop("ss_hap_append: the four matrices must have the same dimensions (samples x variants)")
    if (anyNA(al1) || anyNA(al2) || anyNA(an1) || anyNA(an2)) ss_stop("ss_hap_append: missing values are not allowed")
    if (!all(al1 %in% 0:1) || !all(al2 %in% 0:1)) ss_stop("ss_hap_append: alleles must be 0 or 1")
    if (min(an1, an2) < 1 || max(an1, an2) > 7) ss_stop("ss_hap_append: backgrounds must be 1..K (K <= 7)")
    writeBin(.ss_interleave(matrix(ss_hap_encode(al1, an1), nrow(al1)), matrix(ss_hap_encode(al2, an2), nrow(al1))), h$con)
    invisible(h)
}
ss_hapdose_append <- function(h, d1, d2) {
    d1 <- as.matrix(d1); d2 <- as.matrix(d2)
    if (anyNA(d1) || anyNA(d2) || min(d1, d2) < 0 || max(d1, d2) > 1) ss_stop("ss_hapdose_append: haplotype dosages must be in [0, 1]")
    writeBin(.ss_interleave(matrix(as.raw(round(250 * d1)), nrow(d1)), matrix(as.raw(round(250 * d2)), nrow(d1))), h$con)
    invisible(h)
}
ss_hap_close <- function(h) { close(h$con); if (!file.rename(h$tmp, h$path)) ss_stop("could not rename ", h$tmp); invisible(h$path) }

# The tables. pheno: a data.table with iid first, then the phenotype columns of every replicate (ss_pheno_cols()).
ss_pheno_cols <- function(rep, traits = names(SS_TRAITS)) {
    r <- sprintf("r%03d", as.integer(rep))
    unlist(lapply(traits, function(t) if (t == "tte") paste0(c("tte_time__", "tte_event__"), r) else paste0(t, "__", r)))
}
ss_write_dataset_tables <- function(dir, meta, samples, variants, truth, kinship, pheno) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    meta$format_version <- SS_FORMAT_VERSION
    ss_write_kv(meta, file.path(dir, "dataset.meta.tsv"))
    ss_fwrite(as.data.table(samples), file.path(dir, "samples.tsv"))
    ss_fwrite(as.data.table(variants), file.path(dir, "variants.tsv"))
    ss_fwrite(as.data.table(truth), file.path(dir, "truth.tsv"))
    ss_fwrite(as.data.table(kinship), file.path(dir, "kinship.tsv"))
    ss_fwrite(as.data.table(pheno), file.path(dir, "pheno.tsv.gz"))
    invisible(dir)
}
# ss_finish_dataset(dir): validate, then write _DONE (the last file; ss_open_dataset() refuses a folder without it)
ss_finish_dataset <- function(dir) {
    prob <- ss_validate_dataset(dir, need_done = FALSE)
    if (length(prob)) ss_stop("dataset ", dir, " is not valid:\n  ", paste(prob, collapse = "\n  "))
    f <- list.files(dir, full.names = TRUE); f <- f[basename(f) != "_DONE" & !dir.exists(f)]
    ss_fwrite(.ss_kv_table(c("finished", paste0("file:", basename(f))), c(format(Sys.time(), "%F %T"), as.character(file.size(f)))), file.path(dir, "_DONE"))
    invisible(dir)
}

# --- reading (every analysis) ------------------------------------------------------------------------------------------
# ds <- ss_open_dataset(dir): the handle every method function receives. Small tables are read now, genotypes on demand.
#   ds$dir  ds$meta (named list of strings)  ds$cell_id  ds$block  ds$n  ds$m  ds$K  ds$anc (labels, length K)
#   ds$groups  ds$reps  ds$samples  ds$variants  ds$truth  ds$covariates (column names in ds$samples)
#   ds$idx$bg / $null / $causal: the variant row numbers of each set
ss_open_dataset <- function(dir, check_done = TRUE) {
    if (!dir.exists(dir)) ss_stop("dataset folder not found: ", dir)
    if (check_done && !file.exists(file.path(dir, "_DONE"))) ss_stop("dataset ", dir, " has no _DONE marker: the simulator did not finish it")
    meta <- ss_read_kv(file.path(dir, "dataset.meta.tsv"))
    miss <- setdiff(SS_META_REQUIRED, names(meta)); if (length(miss)) ss_stop(dir, "/dataset.meta.tsv lacks: ", paste(miss, collapse = ", "))
    if (meta$format_version != SS_FORMAT_VERSION) ss_stop("dataset format ", meta$format_version, " but this code reads ", SS_FORMAT_VERSION)
    sp <- function(x) if (is.null(x) || !nzchar(x)) character(0) else strsplit(x, ",", fixed = TRUE)[[1]]
    samples <- ss_fread(file.path(dir, "samples.tsv"), colClasses = list(character = c("iid", "fid", "pid", "mid", "group", "fam_type")))
    variants <- ss_fread(file.path(dir, "variants.tsv"), colClasses = list(character = c("variant_id", "set")))
    truth <- ss_fread(file.path(dir, "truth.tsv"), colClasses = list(character = c("trait", "variant_id", "pattern")))
    ds <- list(dir = normalizePath(dir), meta = meta, cell_id = meta$cell_id, block = as.integer(meta$block), seed = as.integer(meta$seed),
               n = as.integer(meta$n), m = as.integer(meta$m), K = as.integer(meta$K), anc = sp(meta$anc_labels), groups = sp(meta$groups),
               reps = as.integer(meta$reps), traits = sp(meta$traits), covariates = sp(meta$covariates),
               dosage_noise = as.numeric(meta$dosage_noise), la_error = as.numeric(meta$la_error),
               samples = samples, variants = variants, truth = truth,
               idx = lapply(setNames(SS_SET, SS_SET), function(s) which(variants$set == s)))
    class(ds) <- "ss_dataset"
    ds
}
print.ss_dataset <- function(x, ...) cat(sprintf("<ss_dataset %s block %d: n %d, m %d (bg %d, null %d, causal %d), K %d, reps %d>\n", x$cell_id, x$block, x$n, x$m,
                                                  length(x$idx$bg), length(x$idx$null), length(x$idx$causal), x$K, x$reps))

.ss_read_bytes <- function(ds, file, idx) {
    idx <- as.integer(idx)
    if (!length(idx) || anyNA(idx) || min(idx) < 1L || max(idx) > ds$m) ss_stop("variant numbers must be in 1..", ds$m)
    path <- file.path(ds$dir, file); if (!file.exists(path)) ss_stop("missing file: ", path)
    lo <- min(idx); hi <- max(idx); per <- 2 * ds$n
    con <- file(path, "rb"); on.exit(close(con))
    seek(con, where = (lo - 1) * per, origin = "start")
    x <- readBin(con, what = "raw", n = (hi - lo + 1) * per)
    if (length(x) != (hi - lo + 1) * per) ss_stop(path, " is shorter than n * 2 * m bytes")
    a <- array(as.integer(x), c(ds$n, 2L, hi - lo + 1L))
    if (length(idx) != hi - lo + 1L || any(diff(idx) != 1L)) a <- a[, , idx - lo + 1L, drop = FALSE]
    a
}
# ss_read_hap(ds, idx, what): the haplotypes of variants idx (row numbers of ds$variants; a contiguous range is one read).
# Value: list(al1, al2, an1, an2), each an integer n x length(idx) matrix: allele (0/1) and background (1..K) of
# haplotype 1 and 2. what = "obs": the calls an analysis may use (local-ancestry call error applied); "true": the truth
# (for the simulator and for the report's accuracy columns, never for an analysis).
ss_read_hap <- function(ds, idx, what = c("obs", "true")) {
    what <- match.arg(what)
    a <- .ss_read_bytes(ds, paste0("hap_", what, ".bin"), idx)
    B <- dim(a)[3]; al <- a %% 2L; an <- a %/% 2L + 1L
    list(al1 = matrix(al[, 1L, ], ds$n, B), al2 = matrix(al[, 2L, ], ds$n, B), an1 = matrix(an[, 1L, ], ds$n, B), an2 = matrix(an[, 2L, ], ds$n, B))
}
# ss_read_hapdose(ds, idx): list(d1, d2), the observed ALT dosage of each haplotype in [0, 1] (the hard call when the
# dataset has no dosage noise). An analysis that models imputed dosages reads this; hard-call tools read ss_read_hap().
ss_read_hapdose <- function(ds, idx) {
    if (!file.exists(file.path(ds$dir, "hapdose_obs.bin"))) { h <- ss_read_hap(ds, idx); return(list(d1 = h$al1 + 0, d2 = h$al2 + 0)) }
    a <- .ss_read_bytes(ds, "hapdose_obs.bin", idx); B <- dim(a)[3]
    list(d1 = matrix(a[, 1L, ], ds$n, B) / 250, d2 = matrix(a[, 2L, ], ds$n, B) / 250)
}
# From ss_read_hap() (and, for dosages, ss_read_hapdose()): all n x B matrices, whole-matrix arithmetic, no loop over variants
ss_dose <- function(h, hd = NULL) if (is.null(hd)) h$al1 + h$al2 else hd$d1 + hd$d2                       # total ALT dose
ss_hapcount <- function(h, K) lapply(seq_len(K), function(k) (h$an1 == k) + (h$an2 == k))                   # haplotypes on background k
ss_anc_dose <- function(h, K, hd = NULL) {                                                                  # ALT dose on background k
    d1 <- if (is.null(hd)) h$al1 else hd$d1; d2 <- if (is.null(hd)) h$al2 else hd$d2
    lapply(seq_len(K), function(k) d1 * (h$an1 == k) + d2 * (h$an2 == k))
}
# ss_tractor_chunk(ds, idx): the same variants in the shape bin/tractor_model.R's test_chunk() / slice_chunk() take
# (matrices variants x samples, named by background), so the existing engine code runs on a simulated dataset unchanged.
ss_tractor_chunk <- function(ds, idx, dosage = FALSE) {
    h <- ss_read_hap(ds, idx); hd <- if (dosage) ss_read_hapdose(ds, idx) else NULL
    v <- ds$variants[idx]
    list(variant_info = data.table(CHR = v$chr, POS = v$pos, ID = v$variant_id, REF = "G", ALT = "A"),
         hapcount = setNames(lapply(ss_hapcount(h, ds$K), base::t), ds$anc), dosage = setNames(lapply(ss_anc_dose(h, ds$K, hd), base::t), ds$anc))
}
# ss_pheno(ds, trait, rep): the phenotype of one replicate, in sample order.
#   quantitative / binary: list(trait, type, y)
#   tte: list(trait, type, time, event (1 = the event of interest, 0 = anything else), event_code (0 censored,
#        1 event of interest, 2 competing event), entry (delayed entry times from tte_entry__r<NNN>, or NULL))
ss_pheno <- function(ds, trait, rep) {
    if (!trait %in% names(SS_TRAITS)) ss_stop("unknown trait '", trait, "' (", paste(names(SS_TRAITS), collapse = ", "), ")")
    rep <- as.integer(rep); if (is.na(rep) || rep < 1L || rep > ds$reps) ss_stop("replicate ", rep, " is not in 1..", ds$reps)
    cols <- ss_pheno_cols(rep, trait)
    p <- data.table::fread(file.path(ds$dir, "pheno.tsv.gz"), sep = "\t", select = c("iid", cols), na.strings = "NA", colClasses = list(character = "iid"))
    if (!identical(p$iid, ds$samples$iid)) ss_stop("pheno.tsv.gz and samples.tsv differ in samples or order")
    if (trait == "tte") {
        # delayed entry (left truncation): tte_entry__r<NNN> when the dataset was simulated with delayed_entry > 0;
        # entry = NULL otherwise (everyone at risk from time 0)
        ec <- paste0("tte_entry__", sprintf("r%03d", rep)); entry <- NULL
        if (ec %in% names(data.table::fread(file.path(ds$dir, "pheno.tsv.gz"), sep = "\t", nrows = 0L)))
            entry <- as.numeric(data.table::fread(file.path(ds$dir, "pheno.tsv.gz"), sep = "\t", select = ec)[[1]])
        list(trait = trait, type = "tte", time = as.numeric(p[[cols[1]]]), event = as.integer(p[[cols[2]]] == 1L), event_code = as.integer(p[[cols[2]]]), entry = entry)
    }
    else list(trait = trait, type = SS_TRAITS[[trait]], y = as.numeric(p[[cols]]))
}
# ss_covariates(ds, ancestry = TRUE): the numeric covariate matrix every method adjusts for unless its registry row says
# otherwise: the columns named in the meta key "covariates", plus (ancestry = TRUE) the estimated global ancestry
# proportions qhat_2..qhat_K (qhat_1 is left out: the proportions sum to 1). No intercept.
ss_covariates <- function(ds, ancestry = TRUE) {
    cols <- c(ds$covariates, if (ancestry && ds$K > 1) paste0("qhat_", 2:ds$K))
    X <- as.matrix(ds$samples[, cols, with = FALSE]); storage.mode(X) <- "double"; rownames(X) <- ds$samples$iid; X
}
# ss_read_ibd(ds): the related pairs (i < j) with their probabilities of sharing 1 and 2 alleles identical by descent
# (what SPAGRM-type corrections need); ss_read_kinship(ds): sparse symmetric n x n kinship (self-kinship 0.5 on the diagonal for a non-inbred person);
# ss_read_grm(ds) = 2 x kinship, the GRM convention of GENESIS / coxme / the engine. Dimnames = iid.
ss_read_kinship <- function(ds) {
    k <- ss_fread(file.path(ds$dir, "kinship.tsv"))
    M <- Matrix::sparseMatrix(i = k$i, j = k$j, x = k$kinship, dims = c(ds$n, ds$n), symmetric = TRUE, dimnames = list(ds$samples$iid, ds$samples$iid))
    M
}
ss_read_grm <- function(ds) 2 * ss_read_kinship(ds)
ss_read_ibd <- function(ds) { k <- ss_fread(file.path(ds$dir, "kinship.tsv")); k <- k[k$i < k$j]; k[, `:=`(iid1 = ds$samples$iid[i], iid2 = ds$samples$iid[j])][] }

# --- validating ----------------------------------------------------------------------------------------------------------
# ss_validate_dataset(dir): character(0) when the folder meets INTERFACES.md section 1, else one line per problem.
# deep = TRUE also reads every haplotype byte (range of values, agreement of alleles between true and obs when there is
# no dosage noise).
ss_validate_dataset <- function(dir, need_done = TRUE, deep = TRUE) {
    prob <- character(0); add <- function(...) prob <<- c(prob, paste0(...))
    miss <- SS_DATASET_FILES[!file.exists(file.path(dir, SS_DATASET_FILES))]
    if (length(miss)) return(paste0("missing file: ", miss))
    if (need_done && !file.exists(file.path(dir, "_DONE"))) add("no _DONE marker")
    ds <- tryCatch(ss_open_dataset(dir, check_done = FALSE), error = function(e) { add("cannot open: ", conditionMessage(e)); NULL })
    if (is.null(ds)) return(prob)
    n <- ds$n; m <- ds$m; K <- ds$K
    if (!K %in% SS_K_RANGE) add("K = ", K, " is not in 2..7")
    if (length(ds$anc) != K || anyDuplicated(ds$anc)) add("anc_labels must be K distinct labels")
    if (!setequal(ds$traits, names(SS_TRAITS))) add("traits must be exactly: ", paste(names(SS_TRAITS), collapse = ","))
    if (is.na(ds$reps) || ds$reps < 1) add("reps must be >= 1")
    # samples
    s <- ds$samples
    need <- c(SS_SAMPLE_COLS, paste0("q_", seq_len(K)), paste0("qhat_", seq_len(K)), ds$covariates)
    if (length(setdiff(need, names(s)))) add("samples.tsv lacks: ", paste(setdiff(need, names(s)), collapse = ", "))
    else {
        if (nrow(s) != n) add("samples.tsv has ", nrow(s), " rows, meta n = ", n)
        if (anyDuplicated(s$iid)) add("samples.tsv: duplicated iid")
        if (!all(s$group %in% ds$groups)) add("samples.tsv: a group is not listed in the meta key groups")
        if (!all(s$sex %in% 1:2)) add("samples.tsv: sex must be 1 or 2")
        if (!all(s$in_family %in% 0:1)) add("samples.tsv: in_family must be 0 or 1")
        if (!all(s$pid == "0" | s$pid %in% s$iid) || !all(s$mid == "0" | s$mid %in% s$iid)) add("samples.tsv: pid / mid must be 0 or an iid of the dataset")
        for (pre in c("q_", "qhat_")) { Q <- as.matrix(s[, paste0(pre, seq_len(K)), with = FALSE])
            if (anyNA(Q) || any(Q < -1e-8) || any(abs(rowSums(Q) - 1) > 1e-6)) add("samples.tsv: ", pre, "1..", pre, K, " must be proportions that sum to 1") }
        X <- as.matrix(s[, ds$covariates, with = FALSE]); if (!is.numeric(X) || anyNA(X)) add("samples.tsv: covariates must be numeric without NA")
    }
    # variants
    v <- ds$variants
    need <- c(SS_VARIANT_COLS, paste0("af_", seq_len(K)), "af_obs")
    if (length(setdiff(need, names(v)))) add("variants.tsv lacks: ", paste(setdiff(need, names(v)), collapse = ", "))
    else {
        if (nrow(v) != m) add("variants.tsv has ", nrow(v), " rows, meta m = ", m)
        if (anyDuplicated(v$variant_id)) add("variants.tsv: duplicated variant_id")
        if (!all(v$set %in% SS_SET)) add("variants.tsv: set must be one of ", paste(SS_SET, collapse = ", "))
        if (!all(v$chr %in% 1:22)) add("variants.tsv: chr must be 1..22")
        if (is.unsorted(order(v$chr, v$pos))) add("variants.tsv: rows must be sorted by chr, pos")
        if (anyDuplicated(v[, .(chr, pos)])) add("variants.tsv: duplicated chr:pos")
        A <- as.matrix(v[, paste0("af_", seq_len(K)), with = FALSE]); if (anyNA(A) || any(A < 0 | A > 1)) add("variants.tsv: af_<k> must be in [0, 1]")
        if (!length(ds$idx$null)) add("variants.tsv: no variant of set 'null' (type I error needs them)")
    }
    # truth
    tr <- ds$truth
    if (length(setdiff(SS_TRUTH_COLS, names(tr)))) add("truth.tsv lacks: ", paste(setdiff(SS_TRUTH_COLS, names(tr)), collapse = ", "))
    else if (nrow(tr)) {
        if (!all(tr$trait %in% names(SS_TRAITS))) add("truth.tsv: unknown trait")
        if (!all(tr$variant_id %in% v$variant_id[v$set == "causal"])) add("truth.tsv: a variant is not of set 'causal' in variants.tsv")
        if (!all(tr$k %in% seq_len(K))) add("truth.tsv: k must be 1..K")
        if (anyDuplicated(tr[, .(trait, variant_id, k)])) add("truth.tsv: duplicated trait x variant x k")
        if (tr[, .N, by = .(trait, variant_id)][, any(N != K)]) add("truth.tsv: every trait x causal variant needs one row per background (K rows)")
        if (!all(tr$pattern %in% c("shared", "graded", "focal", "opposite", "null"))) add("truth.tsv: pattern must be shared, graded, focal, opposite or null")
        cv <- v$variant_id[v$set == "causal"]
        for (t in names(SS_TRAITS)) if (!setequal(tr[trait == t, unique(variant_id)], cv)) add("truth.tsv: trait ", t, " does not cover every causal variant")
    } else if (length(ds$idx$causal)) add("truth.tsv is empty but variants.tsv has causal variants")
    # kinship
    k <- tryCatch(ss_fread(file.path(dir, "kinship.tsv")), error = function(e) NULL)
    if (is.null(k) || length(setdiff(SS_KINSHIP_COLS, names(k)))) add("kinship.tsv must have columns i, j, kinship, ibd1, ibd2")
    else {
        if (any(k$i < 1 | k$j > n | k$i > k$j)) add("kinship.tsv: need 1 <= i <= j <= n (upper triangle, sample row numbers)")
        if (anyDuplicated(k[, .(i, j)])) add("kinship.tsv: duplicated pair")
        if (!setequal(k[i == j, i], seq_len(n))) add("kinship.tsv: every sample needs its diagonal row (i == j, self-kinship)")
        if (any(k$kinship <= 0 | k$kinship > 1)) add("kinship.tsv: kinship must be in (0, 1]; leave unrelated pairs out")
        if (any(k$ibd1 < 0 | k$ibd2 < 0 | k$ibd1 + k$ibd2 > 1 + 1e-9)) add("kinship.tsv: ibd1, ibd2 must be probabilities with ibd1 + ibd2 <= 1")
        if (any(abs(k$kinship - (k$ibd1 / 4 + k$ibd2 / 2)) > 1e-6)) add("kinship.tsv: kinship must equal ibd1 / 4 + ibd2 / 2 (diagonal: ibd1 0, ibd2 1)")
    }
    # phenotypes
    ph <- tryCatch(data.table::fread(file.path(dir, "pheno.tsv.gz"), sep = "\t", na.strings = "NA", colClasses = list(character = "iid")), error = function(e) NULL)
    if (is.null(ph)) add("pheno.tsv.gz cannot be read")
    else {
        need <- c("iid", ss_pheno_cols(seq_len(max(1L, ds$reps))))
        if (length(setdiff(need, names(ph)))) add("pheno.tsv.gz lacks ", length(setdiff(need, names(ph))), " column(s), e.g. ", paste(head(setdiff(need, names(ph)), 3), collapse = ", "))
        else {
            if (!identical(ph$iid, s$iid)) add("pheno.tsv.gz: iid must equal samples.tsv's, in the same order")
            if (anyNA(ph[, need, with = FALSE])) add("pheno.tsv.gz: missing values are not allowed")
            b <- unlist(ph[, grep("^binary__", need, value = TRUE), with = FALSE]); if (!all(b %in% 0:1)) add("pheno.tsv.gz: binary__* must be 0 or 1")
            e <- unlist(ph[, grep("^tte_event__", need, value = TRUE), with = FALSE]); if (!all(e %in% 0:2)) add("pheno.tsv.gz: tte_event__* must be 0, 1 or 2")
            tt <- unlist(ph[, grep("^tte_time__", need, value = TRUE), with = FALSE]); if (any(tt <= 0)) add("pheno.tsv.gz: tte_time__* must be > 0")
            z <- unlist(ph[, grep("^mrd__", need, value = TRUE), with = FALSE]); if (any(z < 0)) add("pheno.tsv.gz: mrd__* must be >= 0 (zero-heavy, not negative)")
        }
    }
    # haplotypes
    per <- 2 * as.numeric(n) * as.numeric(m)
    hf <- c("hap_true.bin", "hap_obs.bin", if (file.exists(file.path(dir, "hapdose_obs.bin"))) "hapdose_obs.bin")
    for (f in hf) if (file.size(file.path(dir, f)) != per) add(f, ": ", file.size(file.path(dir, f)), " bytes, expected n * 2 * m = ", per)
    if (isTRUE(ds$dosage_noise > 0) && !file.exists(file.path(dir, "hapdose_obs.bin"))) add("dosage_noise > 0 but hapdose_obs.bin is missing")
    if (deep && !length(prob)) {
        step <- max(1L, floor(2e7 / (2 * n)))
        for (lo in seq(1L, m, by = step)) {
            idx <- lo:min(m, lo + step - 1L)
            for (w in c("true", "obs")) { a <- .ss_read_bytes(ds, paste0("hap_", w, ".bin"), idx); if (max(a) > 2L * K - 1L) { add("hap_", w, ".bin: a byte codes a background above K"); break } }
            if (file.exists(file.path(dir, "hapdose_obs.bin")) && max(.ss_read_bytes(ds, "hapdose_obs.bin", idx)) > 250L) { add("hapdose_obs.bin: a byte above 250"); break }
            if (length(prob)) break
        }
    }
    prob
}
