#!/usr/bin/env Rscript
# simstudy/tests/cmp/test_parsers.R: every comparator's result parser on canned output (no program needed)
#   Rscript simstudy/tests/cmp/test_parsers.R [--help]
# The canned tables have the column layout of each tool's documentation (or of a real run here, where the tool could be
# run: plink2, REGENIE, GCTA fastGWA, Tractor, MR-MEGA; FELIX: its own tutorial/example_outputs header).
TEST_HELP <- "Rscript simstudy/tests/cmp/test_parsers.R\n  the comparators' result parsers on canned output"
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), "helper.R"))
load_cmp("plink2", "regenie", "fastgwa", "saige", "gate", "spacox", "gwasurvivr", "genesis", "gmmat", "bolt", "tractor", "tractormix", "felix")
sys.source(file.path(SS_ROOT, "meta", "meta_methods.R"), envir = globalenv())
w <- function(name, lines) { f <- file.path(tmp, name); writeLines(lines, f); f }
tab <- function(...) paste(..., sep = "\t")

# --- shared pieces ---
ok(identical(cmp_orient(c(1, 2), c("A", "G")), c(1, -2)) && throws(cmp_orient(1, "T")), "cmp_orient(): effect of REF is turned round; an unknown allele stops")
ok(identical(cmp_kv(a = 1, b = "x y", c = NA, d = NULL), "a=1;b=x_y") && grepl("^[A-Za-z0-9_.]+=[^;=\t]*(;[A-Za-z0-9_.]+=[^;=\t]*)*$", cmp_kv(m = "a=b;c")), "cmp_kv() writes key=value;key=value and cleans the values")
ok(near(cmp_cauchy(cbind(0.03, 0.03)), 0.03) && near(cmp_cauchy(cbind(c(0.01, 0.5), c(NA, NA))), c(0.01, 0.5)) && is.na(cmp_cauchy(cbind(NA_real_, NA_real_))) &&
   cmp_cauchy(cbind(1e-300, 0.5)) > 0 && cmp_cauchy(cbind(1e-300, 0.5)) < 1e-299, "cmp_cauchy(): equal p stay, NA left out, tiny p do not underflow")
pc <- cmp_cauchy(rbind(c(1e-300, 1), c(1, 1e-10), c(1, 1)))
ok(pc[1] > 0 && pc[1] < 1e-299 && abs(pc[2] / 2e-10 - 1) < 1e-3 && abs(pc[3] - 0.99) < 1e-12 && identical(cmp_cauchy(rbind(c(1, 1e-10))), ss_cauchy(rbind(c(1, 1e-10)))),
   "cmp_cauchy() is ss_cauchy(): p truncated at 0.99 first, so c(1, 1e-10) gives ~2e-10 (not 1), two 1s give 0.99")
d <- cmp_finish(data.table(variant_id = c("a", "b", "c", "*"), test = c("total", "total", "total", "*"), p = c(0.5, NA, 2, NA), junk = 1, status = c(NA, NA, NA, "not_applicable")))
ok(identical(d$status, c("ok", "failed:no_p", "failed:no_p", "not_applicable")) && is.na(d$p[3]) && !"junk" %in% names(d), "cmp_finish(): status from p, a p outside [0, 1] removed, unknown columns dropped")

# --- plink2 --glm ---
f <- w("p.glm.linear", c(tab("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_CT", "A1_FREQ", "TEST", "OBS_CT", "BETA", "SE", "T_STAT", "P", "ERRCODE"),
    tab(1, 1000, "v1", "G", "A", "A", 40, 0.2, "ADD", 100, 0.5, 0.25, 2, 0.0455, "."), tab(1, 2000, "v2", "G", "A", "G", 150, 0.75, "ADD", 100, 0.4, 0.2, 2, 0.0455, "."),
    tab(1, 3000, "v3", "G", "A", "A", 0, 0, "ADD", 100, "NA", "NA", "NA", "NA", "CONST_ALLELE")))
r <- cmp_parse_plink2_glm(f)
ok(identical(r$variant_id, c("v1", "v2", "v3")) && near(r$beta[1:2], c(0.5, -0.4)) && near(r$stat[1:2], c(2, -2)) && near(r$mac[1:2], c(40, 50)) && identical(r$n, rep(100L, 3)), "plink2: beta and statistic for ALT (an A1 = REF row turned round), mac, n")
ok(identical(r$status, c("ok", "ok", "failed:plink2_CONST_ALLELE")) && is.na(r$p[3]), "plink2: a row without p carries plink2's error code")
f <- w("p.glm.logistic.hybrid", c(tab("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_CT", "A1_FREQ", "FIRTH?", "TEST", "OBS_CT", "BETA", "SE", "Z_STAT", "P", "ERRCODE"),
    tab(1, 1000, "v1", "G", "A", "A", 40, 0.2, "N", "ADD", 100, 0.5, 0.25, 2, 0.0455, "."), tab(1, 2000, "v2", "G", "A", "A", 3, 0.015, "Y", "ADD", 100, 1.4, 0.9, 1.55, 0.12, "."),
    tab(1, 2000, "v2", "G", "A", "A", 3, 0.015, "Y", "sex", 100, 1.4, 0.9, 1.55, 0.12, ".")))
r <- cmp_parse_plink2_glm(f); ok(nrow(r) == 2 && identical(r$rule_firth, c(0L, 1L)), "plink2 logistic: ADD rows only; FIRTH? = Y sets rule_firth")
ok(throws(cmp_parse_plink2_glm(w("bad.glm", c(tab("ID", "P"), tab("v1", 0.1))))), "plink2: a table without the needed columns stops")

# --- REGENIE ---
f <- w("r_y.regenie", c("CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA", "1 1000 v1 G A 0.2 100 ADD 0.5 0.25 4 1.34 NA", "1 2000 v2 G A 0.01 100 ADD 1.2 0.6 4 1.34 FIRTH",
    "1 3000 v3 G A 0.02 100 ADD 1.1 0.6 3.4 1.2 SPA", "1 4000 v4 G A 0.02 100 ADD NA NA NA NA TEST_FAIL"))
r <- cmp_parse_regenie(f, binary = TRUE)
ok(near(r$p[1], 10^-1.34) && identical(r$rule_firth, c(0L, 1L, 0L, 0L)) && identical(r$rule_spa, c(0L, 0L, 1L, 0L)) && identical(r$status[4], "failed:regenie_test_fail") && is.na(r$p[4]) && near(r$mac[1], 40), "REGENIE: p from LOG10P, FIRTH / SPA / TEST_FAIL from EXTRA, mac from A1FREQ")
ok(all(is.na(cmp_parse_regenie(f)$rule_firth)), "REGENIE quantitative: the Firth and saddlepoint rules do not exist (NA)")

# --- fastGWA ---
f <- w("o.fastGWA", c(tab("CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA", "SE", "P"), tab(1, "v1", 1000, "A", "G", 200, 0.3, 0.1, 0.05, 0.0455), tab(1, "v2", 2000, "G", "A", 200, 0.6, 0.1, 0.05, 0.0455)))
r <- cmp_parse_fastgwa(f); ok(near(r$beta, c(0.1, -0.1)) && near(r$mac, c(120, 160)) && all(is.na(r$rule_spa)) && near(r$p_base, r$p), "fastGWA: orientation by A1, mac, no saddlepoint rule for the linear model")
f <- w("o2.fastGWA", c(tab("CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "T", "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE"), tab(1, "v1", 1000, "A", "G", 200, 0.3, 3, 1.5, 0.0455, 0.1, 0.05, 0.0455, 1), tab(1, "v2", 2000, "A", "G", 200, 0.01, 3, 1.5, 0.0455, 0.9, 0.5, 0.071, 1)))
r <- cmp_parse_fastgwa(f); ok(identical(r$rule_spa, c(0L, 1L)) && near(r$p_base, c(0.0455, 0.0455)) && near(r$p[2], 0.071), "fastGWA-GLMM: P_noSPA is p_base; rule_spa where the saddlepoint changed the p")

# --- SAIGE (and GATE, which writes the older layout) ---
f <- w("s.txt", c(tab("CHR", "POS", "MarkerID", "Allele1", "Allele2", "AC_Allele2", "AF_Allele2", "MissingRate", "BETA", "SE", "Tstat", "var", "p.value", "p.value.NA", "Is.SPA", "AF_case", "AF_ctrl", "N_case", "N_ctrl"),
    tab(1, 1000, "v1", "G", "A", 40, 0.1, 0, 0.5, 0.25, 8, 16, 0.03, 0.0455, "TRUE", 0.15, 0.09, 50, 150), tab(1, 2000, "v2", "A", "G", 300, 0.75, 0, 0.4, 0.2, 10, 25, 0.0455, 0.0455, "FALSE", 0.7, 0.76, 50, 150)))
r <- cmp_parse_saige(f)
ok(near(r$beta, c(0.5, -0.4)) && identical(r$n, c(200L, 200L)) && near(r$mac, c(40, 100)) && identical(r$rule_spa, c(1L, 0L)) && near(r$p_base, c(0.0455, 0.0455)) && near(r$mac_events, c(15, 30)), "SAIGE binary: Allele2 is the effect allele, n = cases + controls, mac, mac among cases, saddlepoint flag")
f <- w("g.txt", c(tab("CHR", "POS", "SNPID", "Allele1", "Allele2", "AC_Allele2", "AF_Allele2", "N", "BETA", "SE", "Tstat", "p.value", "p.value.NA", "Is.SPA.converge", "varT", "varTstar"), tab(1, 1000, "v1", "G", "A", 40, 0.1, 200, 0.5, 0.25, 8, 0.03, 0.0455, 1, 16, 15)))
r <- cmp_parse_saige(f); ok(r$variant_id == "v1" && r$n == 200L && r$rule_spa == 1L, "GATE / SAIGE < 1.0 layout: SNPID, N, Is.SPA.converge")
ok(throws(cmp_parse_saige(w("s_bad.txt", c(tab("CHR", "POS"), tab(1, 2))))), "SAIGE: not a result table stops")

# --- SPACox through bin/run_spacox.R ---
raw <- w("sp.raw.tsv", c(tab("SNP", "MAF", "missing.rate", "p.value.spa", "p.value.norm", "Stat", "Var", "z"), tab("v1", 0.2, 0, 0.04, 0.05, 6, 9, 2), tab("v2", 0.3, 0, 0.05, 0.05, 6, 9, 2)))
ori <- w("sp.orient.tsv", c(tab("ID", "COUNTED", "FREQ_COUNTED", "STAT_COUNTED"), tab("v1", "A", 0.2, 5.9), tab("v2", "A", 0.7, -6.1)))
r <- cmp_parse_spacox(raw, ori)
ok(near(r$beta, c(6 / 9, -6 / 9)) && near(r$se, c(1 / 3, 1 / 3)) && identical(r$rule_spa, c(1L, 0L)) && near(r$p_base, c(0.05, 0.05)), "SPACox: one-step effect Stat / Var for ALT (minor-allele coding undone), SE, saddlepoint flag")
ok(throws(cmp_parse_spacox(raw, w("sp.o2.tsv", c(tab("ID", "COUNTED", "FREQ_COUNTED", "STAT_COUNTED"), tab("v1", "A", 0.2, 5.9))))), "SPACox: a result row without an orientation row stops")

# --- gwasurvivr ---
f <- w("gs.coxph", c(tab("RSID", "CHR", "POS", "A0", "A1", "exp_freq_A1", "SAMP_MAF", "PVALUE", "HR", "HR_lowerCI", "HR_upperCI", "COEF", "SE.COEF", "Z", "N", "N.EVENT"), tab("v1", 1, 1000, "G", "A", 0.2, 0.2, 0.0455, 1.65, 1, 2.7, 0.5, 0.25, 2, 100, 30), tab("v2", 1, 2000, "A", "G", 0.7, 0.3, 0.0455, 1.65, 1, 2.7, 0.5, 0.25, 2, 100, 30)))
r <- cmp_parse_gwasurvivr(f); ok(near(r$beta, c(0.5, -0.5)) && near(r$stat, c(2, -2)) && near(r$mac, c(40, 60)) && identical(r$n, c(100L, 100L)), "gwasurvivr: COEF for A1, turned to ALT; mac; n")
ok(throws(cmp_parse_gwasurvivr(w("gs_bad.coxph", c(tab("RSID", "PVALUE"), tab("v1", 0.1))))), "gwasurvivr: a table without COEF / SE.COEF stops and names them")

# --- GENESIS ---
a <- data.frame(variant.id = c(2L, 1L), chr = 1L, pos = c(2000L, 1000L), allele.index = 1L, n.obs = 100L, freq = c(0.3, 0.02), MAC = c(60, 4), Score = c(6, 2), Score.SE = c(3, 1), Score.Stat = c(2, 2), Score.pval = c(0.0455, 0.0455), Est = c(2 / 3, 2), Est.SE = c(1 / 3, 1), PVE = 0.01, SPA.pval = c(0.0455, 0.09), SPA.converged = c(NA, TRUE))
r <- cmp_parse_genesis(a, c("v1", "v2")); ok(identical(r$variant_id, c("v2", "v1")) && identical(r$rule_spa, c(0L, 1L)) && near(r$p, c(0.0455, 0.09)) && near(r$p_base, c(0.0455, 0.0455)) && near(r$mac, c(60, 4)), "GENESIS Score.SPA: ids by variant.id, SPA p with the score p as p_base")
r <- cmp_parse_genesis(a[, setdiff(names(a), c("SPA.pval", "SPA.converged"))], c("v1", "v2")); ok(all(is.na(r$rule_spa)) && near(r$p, r$p_base), "GENESIS Score: no saddlepoint rule")
# O6: the stratum GRM is passed to GENESIS as a sparse Matrix, never densified
g <- Matrix::sparseMatrix(i = c(1, 2, 3, 4, 5, 2), j = c(1, 2, 3, 4, 5, 4), x = c(2, 2, 2, 2, 2, 0.5), dims = c(5, 5), symmetric = TRUE, dimnames = list(paste0("s", 1:5), paste0("s", 1:5)))
cm <- genesis_sparse_grm(g, c(2L, 4L, 5L))
ok(methods::is(cm, "sparseMatrix") && methods::is(cm, "symmetricMatrix") && identical(dimnames(cm), list(c("2", "4", "5"), c("2", "4", "5"))) && near(as.numeric(cm[1, 2]), 0.5) && near(as.numeric(cm[2, 1]), 0.5),
   "GENESIS: the stratum GRM stays a sparse symmetric Matrix, named by sample index, with the related pair's entry")
ok(genesis_has_related_pair(cm) && !genesis_has_related_pair(genesis_sparse_grm(g, c(1L, 3L, 5L))) && !genesis_has_related_pair(Matrix::forceSymmetric(Matrix::sparseMatrix(i = 1:2, j = c(2L, 2L), x = c(0, 1), dims = c(2, 2)))),
   "GENESIS: a related pair is found from the stored off-diagonal entries; none (or an explicit zero) means no related pair")
src <- readLines(file.path(SS_ROOT, "comparators", "genesis.R")); code <- sub("#.*$", "", src)
ok(!any(grepl("as.matrix(", code, fixed = TRUE)) && !any(grepl("upper.tri(", code, fixed = TRUE)), "GENESIS wrapper: no as.matrix() of the GRM and no dense upper.tri() test in the code")

# --- GMMAT ---
f <- w("gm.txt", c(tab("SNP", "CHR", "cM", "POS", "A1", "A2", "N", "AF", "SCORE", "VAR", "PVAL"), tab("v1", 1, 0, 1000, "A", "G", 100, 0.2, 6, 9, 0.0455), tab("v2", 1, 0, 2000, "A", "G", 100, 0.9, -6, 9, 0.0455), tab("v3", 1, 0, 3000, "A", "G", 100, 0, 0, 0, "NA")))
r <- cmp_parse_gmmat(f); ok(near(r$beta[1:2], c(2 / 3, -2 / 3)) && near(r$se[1:2], c(1 / 3, 1 / 3)) && near(r$mac[1:2], c(40, 20)) && is.na(r$beta[3]) && is.na(r$p[3]), "GMMAT: one-step effect SCORE / VAR, SE 1 / sqrt(VAR), a zero-variance row has no estimate")

# --- BOLT-LMM ---
f <- w("b.stats", c(tab("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "F_MISS", "BETA", "SE", "P_BOLT_LMM_INF", "P_BOLT_LMM"), tab("v1", 1, 1000, 0, "A", "G", 0.2, 0, 0.5, 0.25, 0.05, 0.04), tab("v2", 1, 2000, 0, "G", "A", 0.2, 0, 0.5, 0.25, 0.05, 0.04)))
r <- cmp_parse_bolt(f); ok(near(r$beta, c(0.5, -0.5)) && near(r$p, c(0.04, 0.04)) && near(r$p_base, c(0.05, 0.05)), "BOLT-LMM: ALLELE1 is the effect allele; p = P_BOLT_LMM, p_base = the infinitesimal model's p")
f2 <- w("b2.stats", c(tab("SNP", "CHR", "BP", "GENPOS", "ALLELE1", "ALLELE0", "A1FREQ", "F_MISS", "BETA", "SE", "P_BOLT_LMM_INF"), tab("v1", 1, 1000, 0, "A", "G", 0.2, 0, 0.5, 0.25, 0.05)))
ok(near(cmp_parse_bolt(f2)$p, 0.05), "BOLT-LMM: without P_BOLT_LMM the infinitesimal p is the p")

# --- Tractor (header of a real run of scripts/run_tractor.R, K = 2) ---
f <- w("t.txt", c(tab("CHR", "POS", "ID", "REF", "ALT", "N", "AF_anc0", "LAprop_anc0", "beta_anc0", "se_anc0", "pval_anc0", "tval_anc0", "AF_anc1", "LAprop_anc1", "beta_anc1", "se_anc1", "pval_anc1", "tval_anc1", "LApval_anc0", "LAeff_anc0"),
    tab(1, 1000, "v1", "G", "A", 100, 0.2, 0.4, 0.5, 0.25, 0.0455, 2, 0.5, 0.6, -0.1, 0.2, 0.62, -0.5, 0.3, 0.1), tab(1, 2000, "v2", "G", "A", 100, 0, 0.4, "NA", "NA", "NA", "NA", 0.5, 0.6, -0.1, 0.2, 0.62, -0.5, 0.3, 0.1)))
r <- cmp_parse_tractor(f, 2L)
ok(nrow(r) == 4 && identical(sort(unique(r$test)), c("anc1", "anc2")) && near(r[variant_id == "v1" & test == "anc1"]$beta, 0.5) && near(r[variant_id == "v1" & test == "anc1"]$mac, 16) && near(r[variant_id == "v1" & test == "anc2"]$mac, 60) && is.na(r[variant_id == "v2" & test == "anc1"]$p), "Tractor: anc<k> from 0 becomes anc<k+1>; mac on the background; a missing fit stays NA")
ok(throws(cmp_parse_tractor(f, 3L)), "Tractor: a table with fewer backgrounds than K stops")

# --- Tractor-Mix ---
f <- w("tm.txt", c(tab("CHR", "POS", "ID", "REF", "ALT", "Chi2", "P", "Eff_anc0", "Eff_anc1", "SE_anc0", "SE_anc1", "Pval_anc0", "Pval_anc1", "AC_count0", "AC_count1", "include_anc0", "include_anc1"),
    tab(1, 1000, "v1", "G", "A", 6.2, 0.045, 0.5, -0.1, 0.25, 0.2, 0.0455, 0.62, 80, 120, 1, 1), tab(1, 2000, "v2", "G", "A", 0.25, 0.62, "NA", -0.1, "NA", 0.2, "NA", 0.62, 12, 120, 0, 1)))
r <- cmp_parse_tractormix(f, 2L)
ok(nrow(r) == 6 && identical(r[test == "joint"]$df, c(2, 1)) && r[variant_id == "v2" & test == "anc1"]$status == "not_applicable" && near(r[variant_id == "v1" & test == "anc2"]$beta, -0.1) && all(grepl("^anc_kept=[12]$", r$rule_other)), "Tractor-Mix: joint test with df = backgrounds kept; a dropped background is not_applicable")

# --- FELIX (the column layout of tutorial/example_outputs/step2_results.tsv, K = 2 here) ---
per <- function(j) paste0(c("AC_Allele2_", "AF_Allele2_", "MissingRate_", "BETA_", "SE_", "Tstat_", "var_", "p.value_", "BETA_c_", "SE_c_", "Tstat_c_", "var_c_", "p.value_c_", "N_haplo_", "Pvalue_haplo_"), j)
hd <- c("CHR", "POS", "MarkerID", "Allele1", "Allele2", per("anc1"), per("anc2"), per("ancALL"), "P_het_admixed", "P_hom_admixed", "P_cct_admixed", "P_het_admixed_c", "P_hom_admixed_c", "P_cct_admixed_c")
row1 <- c("chr1", 1000, "v1", "G", "A", 24, 0.18, 0, 0.41, 0.27, 5.8, 14.2, 0.125, 0.41, 0.27, 5.8, 14.2, 0.125, 135, 0.003,   1, 0.007, 0, "nan", "nan", "nan", "nan", "NA", "nan", "nan", "nan", "nan", "NA", 135, 0.30,
          33, 0.08, 0, 0.37, 0.23, 6.8, 18.4, 0.112, 0.37, 0.23, 6.8, 18.4, 0.112, 400, "NA", 0.29, 0.112, 0.166, 0.29, 0.112, 0.166)
row2 <- c("chr1", 2000, "v2", "G", "A", 50, 0.3, 0, 0.2, 0.1, 5, 10, 0.0455, 0.3, 0.1, 6, 10, 0.0027, 160, 1e-7,   60, 0.25, 0, -0.1, 0.1, -2, 10, 0.32, -0.1, 0.1, -2, 10, 0.32, 240, 0.5,
          110, 0.275, 0, 0.05, 0.07, 3, 20, 0.47, 0.06, 0.07, 3, 20, 0.39, 400, "NA", 0.03, 0.47, 0.06, 0.004, 0.39, 0.008)
f <- w("fx.tsv", c(paste(hd, collapse = "\t"), paste(row1, collapse = "\t"), paste(row2, collapse = "\t")))
r <- cmp_parse_felix(f, 2L)
ok(nrow(r) == 10 && identical(sort(unique(r$test)), c("anc1", "anc2", "het", "primary", "total")), "FELIX: per-background tests, total (P_hom), het (P_het), primary (P_cct)")
ok(near(r[variant_id == "v2" & test == "anc1"]$p, 0.0027) && near(r[variant_id == "v2" & test == "anc1"]$beta, 0.3) && r[variant_id == "v2" & test == "anc1"]$rule_refit == 1L && r[variant_id == "v1" & test == "anc1"]$rule_refit == 0L &&
   near(r[variant_id == "v2" & test == "total"]$p, 0.39) && near(r[variant_id == "v2" & test == "het"]$p, 0.004) && near(r[variant_id == "v2" & test == "primary"]$p, 0.008), "FELIX: the _c_ columns are reported; rule_refit where the conditional refit changed the p")
ok(is.na(r[variant_id == "v1" & test == "anc2"]$p) && near(r[variant_id == "v1" & test == "anc1"]$mac, 24) && near(r[variant_id == "v2" & test == "anc2"]$mac, 60), "FELIX: nan / NA read as missing; mac on the background's haplotypes")
ok(throws(cmp_parse_felix(f, 3L)), "FELIX: a table with fewer backgrounds than K stops")

# --- MR-MEGA (header and rows of a real MR-MEGA 0.2 run here) ---
f <- w("m.result", c(tab("MarkerName", "Chromosome", "Position", "EA", "NEA", "EAF", "Nsample", "Ncohort", "Effects", "beta_0", "se_0", "beta_1", "se_1", "chisq_association", "ndf_association", "P-value_association", "chisq_ancestry_het", "ndf_ancestry_het", "P-value_ancestry_het", "chisq_residual_het", "ndf_residual_het", "P-value_residual_het", "lnBF", "Comments"),
    tab("v000046", 1, 46000, "A", "G", 0.30375, 400, 4, "--+-", -0.107753, 0.067263, 2.35989, 1.90546, 2.00995, 2, 0.366054, 0.855654, 1, 0.354958, 1.1157, 2, 0.57244, -0.381319, "NA"),
    tab("v000053", 1, 53000, "A", "G", 0.0975, 300, 3, "++?+", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "SmallCohortCount")))
r <- meta_parse_mrmega(f)
ok(nrow(r) == 6 && near(r[variant_id == "v000046" & test == "mrmega"]$p, 0.366054) && r[variant_id == "v000046" & test == "mrmega"]$df == 2 && near(r[variant_id == "v000046" & test == "mrmega_het_anc"]$stat, 0.855654) && near(r[variant_id == "v000046" & test == "mrmega_het_res"]$p, 0.57244), "MR-MEGA: the three tests with their statistics and degrees of freedom")
ok(all(r[variant_id == "v000053"]$status == "not_applicable") && all(grepl("comment=SmallCohortCount", r[variant_id == "v000053"]$rule_other)) && all(grepl("^[A-Za-z0-9_.]+=[^;=\t]*(;[A-Za-z0-9_.]+=[^;=\t]*)*$", r$rule_other)), "MR-MEGA: a variant it did not test is not_applicable, with its comment")

# --- every parser's rows are accepted by the result constructor ---
allr <- list(cmp_parse_plink2_glm(file.path(tmp, "p.glm.linear")), cmp_parse_regenie(file.path(tmp, "r_y.regenie"), TRUE), cmp_parse_fastgwa(file.path(tmp, "o2.fastGWA")), cmp_parse_saige(file.path(tmp, "s.txt")),
             cmp_parse_spacox(raw, ori), cmp_parse_gwasurvivr(file.path(tmp, "gs.coxph")), cmp_parse_gmmat(file.path(tmp, "gm.txt")), cmp_parse_tractor(file.path(tmp, "t.txt"), 2L), cmp_parse_tractormix(file.path(tmp, "tm.txt"), 2L), cmp_parse_felix(file.path(tmp, "fx.tsv"), 2L), meta_parse_mrmega(file.path(tmp, "m.result")))
good <- vapply(allr, function(x) { x <- copy(x); if (!"test" %in% names(x)) x[, test := "total"]; x <- cmp_finish(x); z <- tryCatch(do.call(ss_result, as.list(x)), error = function(e) e)
    !inherits(z, "error") && all(grepl(SS_TEST_REGEX, z$test)) && all(grepl(SS_STATUS_REGEX, z$status)) && all(is.na(z$p) == (z$status != "ok")) }, NA)
ok(all(good), paste0("the rows of all ", length(allr), " parsers pass ss_result() with valid test names and statuses"))
finish()
