#!/usr/bin/env Rscript
# simstudy/tests/cmp/test_convert.R: the converters from a contract dataset to the tools' inputs, the per-dataset cache,
# the stratum driver and the availability probes (no external program needed; plink2 / bgzip parts are skipped without them)
#   Rscript simstudy/tests/cmp/test_convert.R [--help]
TEST_HELP <- "Rscript simstudy/tests/cmp/test_convert.R\n  dataset -> tool input converters, cache, stratum driver, probes"
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), "helper.R"))
ds <- quiet(ss_open_dataset(ss_make_fixture(file.path(tmp, "fx"), n = 80L, K = 3L, m_bg = 30L, m_null = 20L, n_causal = 4L, reps = 2L, seed = 11L, dosage_noise = 0.05)))
args <- list(cache_dir = file.path(tmp, "cache"), rep = 1L, tmpdir = tmp)
idx <- cmp_test_idx(ds, args); D <- ss_dose(ss_read_hap(ds, idx))

# --- variant and people sets ---
ok(identical(idx, sort(c(ds$idx$null, ds$idx$causal))) && identical(cmp_test_idx(ds, list(variants = ds$variants$variant_id[c(5, 2)])), c(2L, 5L)) && identical(cmp_test_idx(ds, list(variants = c(5, 2))), c(2L, 5L)) &&
   throws(cmp_test_idx(ds, list(variants = "nope"))), "cmp_test_idx(): null + causal by default; args$variants as ids or row numbers; an unknown id stops")
st <- cmp_strata(ds, "strat"); ok(identical(names(st), ds$groups[ds$groups %in% ds$samples$group]) && sum(lengths(st)) == ds$n && identical(names(cmp_strata(ds, "mega")), "ALL") && throws(cmp_strata(ds, "x")), "cmp_strata(): one stratum per ancestry group, ALL for mega / la")
X <- cmp_covars(ds, st[["G1"]]); Xm <- cmp_covars(ds, seq_len(ds$n), group_dummies = TRUE)
ok(qr(cbind(1, X))$rank == ncol(X) + 1L && length(attr(X, "dropped")) >= 1L && all(grepl("^qhat_", attr(X, "dropped"))), "cmp_covars(): constant columns (global ancestry in a single-background stratum) are dropped and named")
ok(sum(grepl("^grp_", colnames(Xm))) >= 1L && qr(cbind(1, Xm))$rank == ncol(Xm) + 1L, "cmp_covars(group_dummies): group indicators added, full rank kept")
ph <- ss_pheno(ds, "tte", 1L); pb <- ss_pheno(ds, "binary", 1L)
ok(nzchar(cmp_stratum_check(ph, 1:10)) && cmp_stratum_check(ph, seq_len(ds$n), min_n = 30, min_events = 1) == "" && nzchar(cmp_stratum_check(pb, seq_len(ds$n), min_events = ds$n)), "cmp_stratum_check(): too few people / events / cases give a reason")
pt <- cmp_pheno_table(ds, ph, st[["MIX"]]); pq <- cmp_pheno_table(ds, ss_pheno(ds, "quant", 1L), st[["MIX"]])
ok(identical(names(pt)[1:4], c("FID", "IID", "time", "event")) && identical(names(pq)[1:3], c("FID", "IID", "y")) && identical(pt$IID, ds$samples$iid[st[["MIX"]]]) && identical(attr(pt, "covars"), names(pt)[-(1:4)]), "cmp_pheno_table(): FID IID, the trait, the covariates, in the people's order")

# --- PLINK 1 fileset ---
pre <- cmp_plink(ds, args); bim <- fread(paste0(pre, ".bim"), header = FALSE); fam <- fread(paste0(pre, ".fam"), header = FALSE)
ok(identical(bim$V2, ds$variants$variant_id[idx]) && all(bim$V5 == "A") && all(bim$V6 == "G") && identical(as.integer(bim$V4), as.integer(ds$variants$pos[idx])), ".bim: the tested variants, A1 = ALT (A), A2 = REF (G)")
ok(identical(fam$V1, ds$samples$iid) && identical(fam$V2, ds$samples$iid) && identical(as.integer(fam$V5), as.integer(ds$samples$sex)), ".fam: FID = IID = iid, sex")
raw <- readBin(paste0(pre, ".bed"), "raw", n = file.size(paste0(pre, ".bed"))); bpv <- ceiling(ds$n / 4)
code <- matrix(as.integer(raw[-(1:3)]), nrow = bpv)                                  # bytes x variants; 4 people per byte, low bits first
g <- vapply(seq_len(ncol(code)), function(v) as.vector(t(vapply(0:3, function(sh) bitwAnd(bitwShiftR(code[, v], 2L * sh), 3L), integer(bpv))))[seq_len(ds$n)], integer(ds$n))
a1 <- c(2L, NA, 1L, 0L)[g + 1L]                                                      # PLINK 1 codes 00 = hom A1, 10 = het, 11 = hom A2
ok(identical(raw[1:3], as.raw(c(0x6c, 0x1b, 0x01))) && length(raw) == 3 + bpv * length(idx) && identical(matrix(a1, ds$n), matrix(as.integer(D), ds$n)), ".bed: magic bytes, size, and the A1 (ALT) count of every person and variant equals the dataset's dose")
t0 <- file.mtime(paste0(pre, ".bed")); Sys.sleep(1.1); pre2 <- cmp_plink(ds, args)
ok(identical(pre, pre2) && identical(file.mtime(paste0(pre2, ".bed")), t0) && !length(list.files(dirname(dirname(pre)), pattern = "\\.tmp", all.files = TRUE)), "the cache: a file set is written once per dataset and reused; no temporary folder left")
ok(basename(dirname(cmp_plink(ds, args, "bg"))) == "plink_bg" && nrow(fread(paste0(cmp_plink(ds, args, "all"), ".bim"), header = FALSE)) == ds$m && dirname(cmp_plink(ds, list(cache_dir = args$cache_dir, variants = 1:3))) != dirname(pre), "variant sets test / bg / all (and a custom args$variants set) get their own file sets")
p1 <- cmp_plink_onechr(ds, args); b1 <- fread(paste0(p1, ".bim"), header = FALSE)
ok(all(b1$V1 == 1) && identical(b1$V4, seq_len(nrow(b1))) && identical(b1$V2, bim$V2) && file.size(paste0(p1, ".bed")) == file.size(paste0(pre, ".bed")), "cmp_plink_onechr(): same genotypes, every variant on chromosome 1")

# --- relatedness files ---
g <- cmp_grm_gcta(ds, args); sp <- fread(paste0(g, ".grm.sp"), header = FALSE); id <- fread(paste0(g, ".grm.id"), header = FALSE); GR <- as.matrix(ss_read_grm(ds))
ok(all(sp$V1 >= sp$V2) && min(sp$V2) == 0 && identical(id$V2, ds$samples$iid) && near(sp$V3, GR[cbind(sp$V1 + 1L, sp$V2 + 1L)]) && nrow(sp) == sum(GR[lower.tri(GR, diag = TRUE)] != 0), "GCTA sparse GRM: 0-based lower triangle with the diagonal, values = 2 x kinship")
sg <- cmp_grm_saige(ds, args); MM <- as.matrix(Matrix::readMM(sg$mtx))
ok(near(MM, unname(GR)) && identical(readLines(sg$ids), ds$samples$iid), "SAIGE / FELIX sparse GRM: MatrixMarket file reads back as the GRM, with the sample id list")
ok(cmp_has_relatives(ds) && !cmp_has_relatives(ds, which(ds$samples$in_family == 0)), "cmp_has_relatives(): true with the sib pairs, false among singletons")

# --- local-ancestry inputs ---
h <- ss_read_hap(ds, idx)
tp <- cmp_tractor_files(ds, args); dos <- lapply(0:2, function(k) fread(sprintf("%s.anc%d.dosage.txt", tp, k))); hc <- lapply(0:2, function(k) fread(sprintf("%s.anc%d.hapcount.txt", tp, k)))
sm <- function(L) Reduce(`+`, lapply(L, function(x) as.matrix(x[, -(1:5)])))
ok(identical(names(dos[[1]])[1:5], c("CHROM", "POS", "ID", "REF", "ALT")) && identical(names(dos[[1]])[-(1:5)], ds$samples$iid) && identical(dos[[1]]$ID, ds$variants$variant_id[idx]), "Tractor files: header CHROM POS ID REF ALT + sample ids, one row per tested variant")
ok(all(sm(hc) == 2) && identical(unname(sm(dos)), unname(t(D))) && identical(unname(as.matrix(dos[[2]][, -(1:5)])), unname(t(ss_anc_dose(h, 3L)[[2]]))), "Tractor files: hapcounts sum to 2, per-background doses sum to the dose, anc<k> (from 0) = background k + 1")
mf <- cmp_msp(ds, args); ml <- readLines(mf, 2); ms <- fread(mf, skip = 2, header = FALSE)
ok(grepl("^#Subpopulation order/codes: ", ml[1]) && grepl("=0", ml[1]) && grepl("=2", ml[1]) && identical(strsplit(ml[2], "\t")[[1]][1:6], c("#chm", "spos", "epos", "sgpos", "egpos", "n snps")) && length(strsplit(ml[2], "\t")[[1]]) == 6 + 2 * ds$n, ".msp: the two header lines of RFMix v2, two columns per person")
ok(nrow(ms) == length(idx) && identical(unname(as.matrix(ms[, seq(7, ncol(ms), 2), with = FALSE])), unname(t(h$an1) - 1L)) && identical(unname(as.matrix(ms[, seq(8, ncol(ms), 2), with = FALSE])), unname(t(h$an2) - 1L)) && identical(ms$V2, ms$V3), ".msp: one window per variant, 0-based background of each haplotype")
m1 <- fread(cmp_msp(ds, args, onechr = TRUE), skip = 2, header = FALSE); ok(all(m1$V1 == "chr1") && identical(as.integer(m1$V2), 1000L * seq_along(idx)), ".msp on one chromosome: chr1 at 1000, 2000, ...")
v <- cmp_vcf_phased(ds, args, onechr = TRUE); vl <- if (v$bgz) readLines(gzfile(v$file)) else readLines(v$file); body <- fread(text = vl[!grepl("^##", vl)], header = TRUE, sep = "\t")
gt <- as.matrix(body[, -(1:9)])
ok(identical(body$ID, ds$variants$variant_id[idx]) && all(body$REF == "G") && all(body$ALT == "A") && all(body[["#CHROM"]] == "chr1") && identical(unname(gt), unname(matrix(paste0(t(h$al1), "|", t(h$al2)), length(idx)))), "phased VCF: REF G, ALT A, haplotype 1 | haplotype 2 as in the dataset; same positions as the one-chromosome .msp")
if (v$bgz) ok(file.exists(paste0(v$file, ".tbi")), "phased VCF: bgzip-compressed with a tabix index") else skip("phased VCF index", "bgzip / tabix not installed")

# --- plink2-made sets ---
if (!is.na(ss_find_tool("plink2"))) {
    pg <- quiet(cmp_pgen_dosage(ds, args)); ex <- file.path(tmp, "dexp"); quiet(cmp_exec(ss_find_tool("plink2"), c("--pfile", pg, "--export", "A", "--out", ex, "--threads", "1", "--memory", "640"), paste0(ex, ".log")))
    e <- fread(paste0(ex, ".raw")); hd <- ss_read_hapdose(ds, idx); got <- as.matrix(e[, -(1:6)]); want <- hd$d1 + hd$d2
    pv <- fread(paste0(pg, ".pvar"), skip = "#CHROM"); if (grepl("_G$", names(e)[7])) got <- 2 - got            # plink2 --export A counts REF by default
    ok(!is.null(pg) && all(pv$REF == "G") && all(pv$ALT == "A") && identical(pv$ID, ds$variants$variant_id[idx]) && max(abs(got - want)) < 2e-3 && any(abs(got - round(got)) > 0.01), "plink2 dosage set: REF G / ALT A, the ALT dosage of hapdose_obs.bin (d1 + d2), not rounded to hard calls")
    ds0 <- quiet(ss_open_dataset(ss_make_fixture(file.path(tmp, "fx0"), n = 40L, K = 2L, m_bg = 5L, m_null = 5L, n_causal = 1L, reps = 1L, seed = 2L)))
    ok(is.null(cmp_pgen_dosage(ds0, args)), "plink2 dosage set: NULL for a dataset without dosage noise (hard calls are exact)")
    bg <- quiet(cmp_bgen(ds, args)); ok(file.exists(paste0(bg, ".bgen")) && file.size(paste0(bg, ".bgen")) > 0 && nrow(fread(paste0(bg, ".sample"))) == ds$n + 1L, "BGEN 1.2 + .sample written by plink2 --export")
} else for (i in 1:3) skip("plink2-made dosage / BGEN set", "plink2 not installed")

# --- the stratum driver ---
r <- cmp_by_stratum(ds, "quant", list(pooling = "strat", rep = 1L, min_n = 5), function(keep, s, ph) { if (s == "G2") stop("boom"); data.table(variant_id = ds$variants$variant_id[idx[1:2]], p = c(0.5, NA)) })
ok(all(c("G1", "G2", "MIX") %in% r$stratum) && r[stratum == "G2"]$variant_id == "*" && r[stratum == "G2"]$status == "failed:boom" && identical(r[stratum == "MIX"]$status, c("ok", "failed:no_p")) && all(r[variant_id != "*"]$test == "total"), "cmp_by_stratum(): a stratum whose tool fails gets one '*' row with the reason; the others keep their rows")
r <- cmp_by_stratum(ds, "quant", list(pooling = "strat", rep = 1L, min_n = 1000), function(keep, s, ph) stop("never"))
ok(inherits(r, "ss_status") && r$status == "not_applicable", "cmp_by_stratum(): every stratum too small -> the call is not_applicable")
ok(throws(cmp_by_stratum(ds, "quant", list(pooling = "mega", rep = 1L), function(keep, s, ph) stop("boom"))), "cmp_by_stratum(): a failure of the one pooled analysis goes up to the runner")

# --- probes: recorded once, never silent ---
load_cmp("plink2", "bolt", "gmmat"); pt <- ss_cmp_probe_table()
ok(nrow(pt) == length(SS_CMP_NAMES) + 1L && all(pt$status %in% c("installed", "not_installed")) && all(c("tool", "status", "path", "version", "detail") %in% names(pt)) && all(nzchar(pt$detail[pt$status == "not_installed"])), "ss_cmp_probe_table(): one row per comparator + MR-MEGA, with the reason for each one that is not installed")
old <- Sys.getenv("SS_TOOL_BOLT", NA); Sys.setenv(SS_TOOL_BOLT = file.path(tmp, "absent")); pb <- ss_cmp_probe("bolt", refresh = TRUE); no <- cmp_require("bolt")
ok(pb$status == "not_installed" && inherits(no, "ss_status") && no$status == "not_installed" && inherits(ss_cmp_bolt(ds, "quant", "A", args), "ss_status"), "a missing program: the probe says not_installed and the wrapper returns that status instead of running")
if (is.na(old)) Sys.unsetenv("SS_TOOL_BOLT") else Sys.setenv(SS_TOOL_BOLT = old)
reg <- ss_registry(); cmp <- reg[family == "comparator"]
src <- vapply(seq_len(nrow(cmp)), function(i) { e <- new.env(parent = globalenv()); z <- tryCatch({ sys.source(file.path(SS_ROOT, cmp$file[i]), envir = e); is.function(e[[cmp$fn[i]]]) }, error = function(err) FALSE); z }, NA)
ok(all(src) && nrow(cmp) >= 20L, paste0("every comparator row of the registry (", nrow(cmp), ") has its file and function"))
na <- vapply(c("cmp.plink2.mega", "cmp.fastgwa.mega", "cmp.bolt.mega", "cmp.genesis.mega", "cmp.gmmat.mega", "cmp.saige.mega", "cmp.tractor.la", "cmp.tractormix.la", "cmp.felix.la"), function(m) ss_run_method(m, ds, "tte", 1L)$call$status, "")
ok(all(na %in% c("not_applicable", "not_installed")), "methods without a time-to-event model answer not_applicable (or not_installed), never a table, for tte")
finish()
