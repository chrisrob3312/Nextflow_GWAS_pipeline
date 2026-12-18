#!/usr/bin/env Rscript
# ============================================================================
# test_related_traits_coloc.R: bin/run_colocalization.R --mode related_traits (bin/related_traits_coloc.R)
# ============================================================================
# Simulated summary statistics for three traits measured on the same (made-up) children, MRD_LEVEL (linear
# trend), EFS and OS (Cox), correlated as an MRD level, an event and a death would be (null-z correlation
# MRD-EFS 0.3, EFS-OS 0.5, MRD-OS 0.2):
#   background  4,000 unlinked null variants (chr1), the LD-pruned list the trait correlation is estimated from
#   region A    chr2, 100 variants in AR(1) LD (r = 0.6^|i-j|), one causal variant (a50) shared by ALL three traits
#   region B    chr3, the same layout, one causal variant (b50) shared by EFS and OS only, nothing for MRD_LEVEL
#   region C    chr4, 5 variants: too few to test (skipped, written to .related_skipped.tsv)
# OS's table has a block of variants with REF/ALT swapped (beta negated) and region A's LD file holds a few
# variants on the other allele (row and column negated), so both alignments are exercised.
#
# What is asserted: the correlation estimate is mashr's estimate_null_correlation_simple rule (equal to it on the
# same variants) and near the truth's truncated value; HyPrColoc groups A as MRD_LEVEL, EFS, OS and B as EFS, OS
# (MRD_LEVEL not in B's cluster), with both trait_cor_model rows; mvSuSiE gives one credible set per region whose
# lead is the causal variant and whose traits_called are all three for A and EFS,OS for B; reruns give identical
# tables; and the fail-closed paths: too few null variants, no null list or correlation, a non-positive-definite
# correlation file, a missing SE column, an N mismatch, an unknown pattern trait, a bad --mode, a missing engine
# package, and an older susieR already loaded.
#
# The engines come from the library in RT_TEST_LIB (built by bin/install_related_traits_pkgs.sh <dir> all); without
# hyprcoloc / mvsusieR there, their checks are reported as SKIP, not as passed.
#   RT_TEST_LIB=<dir> Rscript tests/test_related_traits_coloc.R
# ============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])))
REPO <- normalizePath(file.path(here, ".."))
SCRIPT <- file.path(REPO, "bin", "run_colocalization.R")
LIB <- Sys.getenv("RT_TEST_LIB", "")

n_ok <- 0L; n_fail <- 0L; n_skip <- 0L
ok <- function(msg) { n_ok <<- n_ok + 1L; cat("ok    ", msg, "\n") }
bad <- function(msg) { n_fail <<- n_fail + 1L; cat("FAIL  ", msg, "\n") }
skip <- function(msg) { n_skip <<- n_skip + 1L; cat("SKIP  ", msg, "\n") }
check <- function(cond, msg, detail = "") if (isTRUE(cond)) ok(msg) else bad(paste0(msg, if (nzchar(detail)) paste0(" -- ", detail) else ""))

has_in_lib <- function(p) nzchar(LIB) && nzchar(system.file(package = p, lib.loc = LIB))
HAVE_H <- has_in_lib("hyprcoloc")
HAVE_M <- has_in_lib("mvsusieR") && has_in_lib("mashr") && has_in_lib("susieR")
if (!nzchar(LIB)) cat("note   RT_TEST_LIB is not set: the engine checks are skipped\n")

W <- tempfile("rt_test_"); dir.create(W)
on.exit(unlink(W, recursive = TRUE), add = TRUE)

# ---------------------------------------------------------------------------- simulate
set.seed(20261218)
TR <- c("MRD_LEVEL", "EFS", "OS")
V <- matrix(c(1, .3, .2, .3, 1, .5, .2, .5, 1), 3, dimnames = list(TR, TR))
N_CHILD <- 5000                     # made up; one N for every trait (same children)
SE <- 0.07
cV <- chol(V)
nb <- 4000
Zbg <- matrix(rnorm(nb * 3), nb) %*% cV
J <- 100; RLD <- 0.6^abs(outer(1:J, 1:J, "-")); cR <- chol(RLD)
region_z <- function(ncp, j = 50) t(cR) %*% matrix(rnorm(J * 3), J) %*% cV + outer(RLD[, j], ncp)
Za <- region_z(c(8, 8, 8)); Zb <- region_z(c(0, 8, 8)); Zc <- matrix(rnorm(15), 5) %*% cV
alle <- function(n) { a <- sample(c("A", "C"), n, TRUE); data.table(REF = a, ALT = ifelse(a == "A", "G", "T")) }   # no strand-ambiguous pairs
mk <- function(chr, pos, idp, Z) cbind(data.table(CHR = chr, POS = pos, ID = paste0(idp, seq_along(pos))), alle(length(pos)), Z1 = Z[, 1], Z2 = Z[, 2], Z3 = Z[, 3])
V_bg <- mk(1L, seq_len(nb) * 1000L, "n", Zbg)
V_a <- mk(2L, seq_len(J) * 100L + 1e6, "a", Za)
V_b <- mk(3L, seq_len(J) * 100L + 1e6, "b", Zb)
V_c <- mk(4L, seq_len(5) * 100L + 1e6, "c", Zc)
ALLV <- rbind(V_bg, V_a, V_b, V_c)
write_trait <- function(k, file, swap = integer()) {
    d <- ALLV[, .(CHR, POS, ID, REF, ALT, N = N_CHILD, BETA_TOTAL = get(paste0("Z", k)) * SE, SE_P_TOTAL = SE, P_TOTAL = 2 * pnorm(-abs(get(paste0("Z", k)))))]
    if (length(swap)) { r <- d$REF[swap]; d$REF[swap] <- d$ALT[swap]; d$ALT[swap] <- r; d$BETA_TOTAL[swap] <- -d$BETA_TOTAL[swap] }
    fwrite(d, file, sep = "\t"); file
}
F_MRD <- write_trait(1, file.path(W, "mrd.tsv"))
F_EFS <- write_trait(2, file.path(W, "efs.tsv"))
SWAP <- c(1:300, nb + 40:60)                         # some background and some of region A (around its causal variant)
F_OS <- write_trait(3, file.path(W, "os.tsv"), SWAP)
null_file <- file.path(W, "null.txt"); writeLines(V_bg$ID, null_file)
regions <- file.path(W, "regions.tsv")
fwrite(data.table(region_id = c("A", "B", "C"), chr = c(2, 3, 4), start = 1e6, end = 1e6 + 20000), regions, sep = "\t")
ld_dir <- file.path(W, "ld"); dir.create(ld_dir)
save_ld <- function(id, vv, R, flip = integer()) {
    ref <- vv$REF; alt <- vv$ALT
    if (length(flip)) { ref[flip] <- vv$ALT[flip]; alt[flip] <- vv$REF[flip]; s <- rep(1, nrow(R)); s[flip] <- -1; R <- R * outer(s, s) }
    saveRDS(list(LD = R, value = "r", variants = list(chr = vv$CHR, pos = vv$POS, ref = ref, alt = alt)), file.path(ld_dir, paste0(id, ".ld.rds")))
}
save_ld("A", V_a, RLD, flip = c(10, 49, 51, 90)); save_ld("B", V_b, RLD); save_ld("C", V_c, 0.5^abs(outer(1:5, 1:5, "-")))
TRAITS <- sprintf("MRD_LEVEL=%s:trend,EFS=%s:cox,OS=%s:cox", F_MRD, F_EFS, F_OS)

run <- function(extra, prefix, lib = LIB) {
    out <- file.path(W, prefix)
    env <- if (nzchar(lib)) paste0("R_LIBS=", lib) else character()
    a <- c(SCRIPT, "--mode", "related_traits", "--rt_traits", TRAITS, "--rt_regions", regions, "--rt_ld_dir", ld_dir, "--output_prefix", out, extra)
    if (nzchar(lib) && !any(extra == "--rt_rlib")) a <- c(a, "--rt_rlib", lib)
    log <- suppressWarnings(system2("Rscript", a, stdout = TRUE, stderr = TRUE, env = env))
    list(status = if (is.null(attr(log, "status"))) 0L else attr(log, "status"), log = paste(log, collapse = "\n"), prefix = out)
}
tail_of <- function(r) paste(tail(strsplit(r$log, "\n")[[1]], 6), collapse = " | ")

# ---------------------------------------------------------------------------- the library functions
local({
    e <- new.env()
    sys.source(file.path(REPO, "bin", "coloc_match.R"), envir = e)
    sys.source(file.path(REPO, "bin", "related_traits_coloc.R"), envir = e)
    tabs <- list(MRD_LEVEL = e$rt_read_trait(F_MRD, "BETA_TOTAL", "SE_P_TOTAL", "MRD_LEVEL"),
                 EFS = e$rt_read_trait(F_EFS, "BETA_TOTAL", "SE_P_TOTAL", "EFS"),
                 OS = e$rt_read_trait(F_OS, "BETA_TOTAL", "SE_P_TOTAL", "OS"))
    al <- e$rt_align(tabs)
    check(nrow(al$v) == nrow(ALLV) && al$counts[trait == "OS"]$n_sign_flipped == length(SWAP),
          sprintf("alignment: all %d variants kept, the %d swapped OS rows flipped back", nrow(ALLV), length(SWAP)),
          sprintf("kept %d, flipped %s", nrow(al$v), al$counts[trait == "OS"]$n_sign_flipped))
    Z <- al$B / al$S
    check(max(abs(Z[V_a$ID, "OS"] - V_a$Z3)) < 1e-8, "alignment: OS z in region A equals the simulated z after the swap is undone")
    C <- e$rt_null_cor(Z, V_bg$ID, 2, 1000)
    zb <- Z[V_bg$ID, ]; keep <- apply(abs(zb) < 2, 1, all)
    check(max(abs(unclass(C) - cov2cor(cov(zb[keep, ])))) < 1e-12 && attr(C, "n_null") == sum(keep),
          "null correlation: cor of z at |z| < 2 in every trait among the pruned list (mashr::estimate_null_correlation_simple's rule)")
    if (HAVE_M) {
        mv <- tryCatch({
            suppressPackageStartupMessages(requireNamespace("mashr", lib.loc = LIB, quietly = TRUE))
            md <- mashr::mash_set_data(al$B[V_bg$ID, ], al$S[V_bg$ID, ])
            mashr::estimate_null_correlation_simple(md, z_thresh = 2)
        }, error = function(err) err)
        if (inherits(mv, "error")) bad(paste("mashr::estimate_null_correlation_simple did not run:", conditionMessage(mv)))
        else check(max(abs(unclass(C) - mv)) < 1e-10, "null correlation equals mashr::estimate_null_correlation_simple(z_thresh = 2) on the same variants",
                   paste(round(max(abs(unclass(C) - mv)), 12)))
    } else skip("mashr not in RT_TEST_LIB: the equality with mashr::estimate_null_correlation_simple is not checked")
    # the truncation at |z| < 2 attenuates the correlation; its expected value is the truncated-normal correlation, computed by simulation
    zz <- matrix(rnorm(4e5 * 3), ncol = 3) %*% cV; tk <- apply(abs(zz) < 2, 1, all); Ct <- cor(zz[tk, ])
    check(max(abs(unclass(C) - Ct)) < 0.06 && all(unclass(C)[upper.tri(C)] > 0),
          sprintf("null correlation near its truncated expectation (est %s vs %s; untruncated truth 0.3 / 0.2 / 0.5)",
                  paste(round(unclass(C)[upper.tri(C)], 3), collapse = "/"), paste(round(Ct[upper.tri(Ct)], 3), collapse = "/")))
    r <- tryCatch(e$rt_null_cor(Z, V_bg$ID[1:500], 2, 1000), error = function(err) conditionMessage(err))
    check(is.character(r) && grepl("fewer than --rt_min_null 1000", r) && grepl("identity is NOT used", r), "rt_null_cor: too few null variants stops (no identity in its place)")
    r <- tryCatch(e$rt_check_cor(matrix(c(1, .99, .99, .99, 1, .5, .99, .5, 1), 3), "test"), error = function(err) conditionMessage(err))
    check(is.character(r) && grepl("not positive definite", r), "rt_check_cor: a non-positive-definite matrix stops")
    r <- tryCatch(e$rt_parse_traits(sprintf("A=%s:cox", F_EFS)), error = function(err) conditionMessage(err))
    check(is.character(r) && grepl("at least two", r), "rt_parse_traits: one trait stops")
    r <- tryCatch(e$rt_parse_traits(sprintf("A=%s:cox,B=%s:weibull", F_EFS, F_OS)), error = function(err) conditionMessage(err))
    check(is.character(r) && grepl("kind 'weibull'", r), "rt_parse_traits: an unknown kind stops")
})

# ---------------------------------------------------------------------------- the full run
read_out <- function(p, what) { f <- paste0(p, what); if (file.exists(f)) fread(f) else NULL }
if (HAVE_H && HAVE_M) {
    r1 <- run(c("--rt_null_snps", null_file, "--rt_n", N_CHILD), "run1")
    check(r1$status == 0L && grepl("Done (related_traits)", r1$log, fixed = TRUE), "--mode related_traits --rt_method both: runs to the end", tail_of(r1))
    h <- read_out(r1$prefix, ".related_hyprcoloc.tsv"); m <- read_out(r1$prefix, ".related_mvsusie_cs.tsv")
    sk <- read_out(r1$prefix, ".related_skipped.tsv"); ct <- read_out(r1$prefix, ".related_trait_cor.tsv")
    al <- read_out(r1$prefix, ".related_alignment.tsv")
    if (is.null(h) || is.null(m)) bad("output tables missing") else {
        cl <- function(reg, cm) { x <- h[region_id == reg & trait_cor_model == cm & !is.na(posterior_prob)]; if (nrow(x)) paste(x$traits, collapse = "|") else "none" }
        cand <- function(reg, cm) h[region_id == reg & trait_cor_model == cm & !is.na(posterior_prob)]$candidate_snp
        check(cl("A", "estimated") == "MRD_LEVEL, EFS, OS" && identical(cand("A", "estimated"), "a50"),
              "HyPrColoc (estimated trait.cor, sample.overlap 1): region A is one cluster of MRD_LEVEL, EFS, OS at a50", cl("A", "estimated"))
        check(cl("B", "estimated") == "EFS, OS" && identical(cand("B", "estimated"), "b50") && !any(h[region_id == "B" & trait_cor_model == "estimated"]$in_cluster_MRD_LEVEL),
              "HyPrColoc (estimated): region B is EFS, OS at b50; MRD_LEVEL in no cluster", cl("B", "estimated"))
        check(cl("A", "identity") == "MRD_LEVEL, EFS, OS" && cl("B", "identity") == "EFS, OS",
              "HyPrColoc identity sensitivity rows: the same groupings", paste(cl("A", "identity"), cl("B", "identity")))
        check(all(c("z_model", "n_note", "in_cluster_EFS") %in% names(h)) && all(grepl("not validated", h$z_model)),
              "HyPrColoc rows carry z_model (Wald z; Cox not validated) and per-trait in_cluster_ columns")
        ma <- m[region_id == "A" & !is.na(cs)]; mb <- m[region_id == "B" & !is.na(cs)]
        check(nrow(ma) == 1 && ma$traits_called == "MRD_LEVEL,EFS,OS" && ma$lead_variant == "a50",
              "mvSuSiE: region A has one credible set, lead a50, called in MRD_LEVEL, EFS and OS (lfsr < 0.01)",
              paste(nrow(ma), paste(ma$traits_called, collapse = ";"), paste(ma$lead_variant, collapse = ";")))
        check(nrow(mb) == 1 && mb$traits_called == "EFS,OS" && mb$lead_variant == "b50" && mb$lfsr_MRD_LEVEL > 0.01,
              "mvSuSiE: region B has one credible set, lead b50, called in EFS and OS only (MRD_LEVEL lfsr above 0.01)",
              paste(nrow(mb), paste(mb$traits_called, collapse = ";"), paste(mb$lead_variant, collapse = ";"), paste(signif(mb$lfsr_MRD_LEVEL, 3), collapse = ";")))
        check(all(m$converged) && all(m$lfsr_threshold == 0.01), "mvSuSiE: every region converged; lfsr_threshold written")
        check(!is.null(sk) && identical(sk$region_id, "C") && grepl("min_shared_snps", sk$reason), "region C (5 variants): skipped and written to .related_skipped.tsv")
        check(!is.null(ct) && nrow(ct) == 3 && all(ct$n_null > 1000) && grepl("null z", ct$source[1]), "the trait correlation is written with its n_null and source")
        check(!is.null(al) && al[trait == "OS"]$n_sign_flipped == length(SWAP), "alignment table: OS's swapped rows counted")
        check(grepl("LD sign flipped for 4", r1$log, fixed = TRUE), "region A's 4 LD variants on the other allele were re-signed")
        r2 <- run(c("--rt_null_snps", null_file, "--rt_n", N_CHILD), "run2")
        same <- all(vapply(c(".related_hyprcoloc.tsv", ".related_mvsusie_cs.tsv", ".related_mvsusie_pip.tsv", ".related_trait_cor.tsv"), function(x)
            identical(readLines(paste0(r1$prefix, x)), readLines(paste0(r2$prefix, x))), NA))
        check(r2$status == 0L && same, "a rerun writes identical tables (HyPrColoc's runif jitter is seeded)")
        # the saved correlation, read back
        r3 <- run(c("--rt_trait_cor", paste0(r1$prefix, ".related_trait_cor.tsv"), "--rt_method", "hyprcoloc"), "run3")
        h3 <- read_out(r3$prefix, ".related_hyprcoloc.tsv")
        check(r3$status == 0L && !is.null(h3) && identical(readLines(paste0(r1$prefix, ".related_hyprcoloc.tsv")), readLines(paste0(r3$prefix, ".related_hyprcoloc.tsv"))),
              "--rt_trait_cor (the saved matrix) gives the same HyPrColoc table as estimating it, without --rt_n (opt$rt_n once partial-matched rt_null_z)", tail_of(r3))
    }
} else skip("hyprcoloc and mvsusieR not both in RT_TEST_LIB: the grouping checks (regions A and B, both engines) are not run")

# ---------------------------------------------------------------------------- fail closed
expect_fail <- function(extra, pattern, msg, need = HAVE_H, prefix = "f", lib = LIB) {
    if (!need) { skip(paste(msg, "(engine not in RT_TEST_LIB)")); return(invisible()) }
    r <- run(extra, prefix, lib)
    check(r$status != 0L && grepl(pattern, r$log, fixed = TRUE), msg, paste0("status ", r$status, ": ", tail_of(r)))
}
short_null <- file.path(W, "null_short.txt"); writeLines(V_bg$ID[1:400], short_null)
expect_fail(c("--rt_null_snps", short_null, "--rt_method", "hyprcoloc"), "fewer than --rt_min_null", "too few null variants: exit 1, the identity not used", prefix = "f1")
expect_fail(c("--rt_method", "hyprcoloc"), "it is never assumed to be the identity", "neither --rt_null_snps nor --rt_trait_cor: exit 1", prefix = "f2")
npd <- file.path(W, "npd.tsv")
fwrite(data.table(trait = TR, MRD_LEVEL = c(1, .99, .99), EFS = c(.99, 1, .5), OS = c(.99, .5, 1)), npd, sep = "\t")
expect_fail(c("--rt_trait_cor", npd, "--rt_method", "hyprcoloc"), "not positive definite", "a non-positive-definite --rt_trait_cor: exit 1", prefix = "f3")
expect_fail(c("--rt_null_snps", null_file, "--rt_method", "hyprcoloc", "--rt_se_col", "SE_NOPE"), "no column SE_NOPE", "a missing SE column: exit 1, naming it", prefix = "f4")
expect_fail(c("--rt_null_snps", null_file, "--rt_n", "4000"), "differ from --rt_n 4000", "tables' N differ from --rt_n: exit 1 (without --rt_allow_n_mismatch)",
            need = HAVE_H && HAVE_M, prefix = "f5")
expect_fail(c("--rt_null_snps", null_file, "--rt_n", N_CHILD, "--rt_patterns", "X=EFS+DFS"), "not in --rt_traits", "an --rt_patterns trait not in --rt_traits: exit 1",
            need = HAVE_H && HAVE_M, prefix = "f6")
expect_fail(c("--rt_null_snps", null_file), "mvSuSiE needs --rt_n", "--rt_method both without --rt_n: exit 1", need = HAVE_H && HAVE_M, prefix = "f7")
r <- suppressWarnings(system2("Rscript", c(SCRIPT, "--mode", "pairs"), stdout = TRUE, stderr = TRUE))
check(!is.null(attr(r, "status")) && grepl("--mode must be qtl or related_traits", paste(r, collapse = " "), fixed = TRUE), "--mode pairs: refused")
# a missing engine package: the default library (no RT_TEST_LIB) is asked for mvSuSiE
if (!nzchar(system.file(package = "mvsusieR", lib.loc = .libPaths()))) {
    r <- run(c("--rt_null_snps", null_file, "--rt_n", N_CHILD, "--rt_method", "mvsusie"), "f8", lib = "")
    check(r$status != 0L && grepl("not installed: mvsusieR", r$log, fixed = TRUE) && grepl("nothing is run in their place", r$log, fixed = TRUE),
          "mvsusieR missing from every library: exit 1 before any work, naming it", tail_of(r))
    check(!file.exists(file.path(W, "f8.related_alignment.tsv")), "... and nothing is written")
} else skip("mvsusieR is in the default library, so its absence cannot be tested here")
# an older susieR loaded before the related-traits library is put first
old_susie <- nzchar(system.file(package = "susieR", lib.loc = .libPaths())) && utils::packageVersion("susieR", lib.loc = .libPaths()) < "0.15.54"
if (old_susie && HAVE_M) {
    code <- sprintf('suppressPackageStartupMessages(library(data.table)); source("%s"); loadNamespace("susieR"); rt_use_rlib("%s", TRUE)',
                    file.path(REPO, "bin", "related_traits_coloc.R"), LIB)
    r <- suppressWarnings(system2("Rscript", c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE))
    check(!is.null(attr(r, "status")) && grepl("was already loaded before --mode related_traits started", paste(r, collapse = " "), fixed = TRUE),
          "an older susieR already loaded: rt_use_rlib stops (R cannot swap a loaded package)", paste(tail(r, 3), collapse = " | "))
} else skip("no susieR < 0.15.54 in the default library (or no RT_TEST_LIB): the loaded-old-susieR check is not run")

# ---------------------------------------------------------------------------- settings
rr <- system2("bash", c("-c", shQuote(sprintf('source "%s/bin/run_record.sh"; printf "%%s\\n" "${RR_SWITCHES[@]}"', REPO))), stdout = TRUE, stderr = TRUE)
sw <- tstrsplit(grep("^COLOC_RT_", rr, value = TRUE), "|", fixed = TRUE)
sw <- setNames(sw[[2]], sw[[1]])
src <- readLines(SCRIPT)
optdef <- function(o) { i <- grep(sprintf('make_option(c("--%s")', o), src, fixed = TRUE); if (!length(i)) return(NA_character_)
    d <- sub("^default = ", "", regmatches(src[i], regexpr('default = ("[^"]*"|[0-9.]+L?|NULL)', src[i])))
    if (d == "NULL") "NULL" else gsub('"|(?<=[0-9])L$', "", d, perl = TRUE) }
pairs <- c(COLOC_RT_METHOD = "rt_method", COLOC_RT_NULL_Z = "rt_null_z", COLOC_RT_MIN_NULL = "rt_min_null", COLOC_RT_BETA_COL = "rt_beta_col",
           COLOC_RT_SE_COL = "rt_se_col", COLOC_RT_COX_PRIOR = "rt_cox_prior", COLOC_RT_LFSR = "rt_lfsr", COLOC_RT_L = "rt_L",
           COLOC_RT_COVERAGE = "rt_coverage", COLOC_RT_PATTERNS = "rt_patterns", COLOC_RT_RLIB = "rt_rlib")
mism <- vapply(names(pairs), function(n) { d <- optdef(pairs[[n]]); want <- if (is.na(sw[n])) "<missing>" else sw[[n]]
    if (identical(d, "NULL")) d <- ""; if (identical(d, want)) "" else sprintf("%s=%s vs --%s %s", n, want, pairs[[n]], d) }, "")
check(all(mism == ""), "every COLOC_RT_* default in RR_SWITCHES equals its run_colocalization.R option default", paste(mism[nzchar(mism)], collapse = "; "))
st <- readLines(file.path(REPO, "config", "gwas_settings.txt"))
miss_st <- names(pairs)[!vapply(names(pairs), function(n) any(st == sprintf("# %s = %s", n, sw[[n]]) | (sw[[n]] == "" & st == sprintf("# %s =", n))), NA)]
check(length(miss_st) == 0, "config/gwas_settings.txt carries each COLOC_RT_* default as a commented line", paste(miss_st, collapse = ", "))

cat(sprintf("\n%d passed, %d failed, %d skipped\n", n_ok, n_fail, n_skip))
quit(status = if (n_fail > 0) 1 else 0)
