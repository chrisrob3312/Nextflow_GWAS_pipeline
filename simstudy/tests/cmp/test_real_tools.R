#!/usr/bin/env Rscript
# simstudy/tests/cmp/test_real_tools.R: every comparator and MR-MEGA REALLY run, through the runner, on a toy dataset
#   Rscript simstudy/tests/cmp/test_real_tools.R [--help]
# A program that is not installed is SKIPPED by name (and the test then checks that the runner records not_installed
# for it, never a table). Programs are found on PATH or through SS_TOOL_<NAME> (lib/util.R ss_find_tool()); Tractor's
# script through SS_TOOL_RUN_TRACTOR_PY. Where a tool runs, its numbers are checked against R's own lm / glm on the
# same data (plink2, Tractor) or against plink2 (the mixed-model tools: same direction and close p-values on a toy set
# where relatives are few).
TEST_HELP <- "Rscript simstudy/tests/cmp/test_real_tools.R\n  runs every installed comparator and MR-MEGA for real on a toy dataset; skips (by name) what is not installed"
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), "helper.R"))
sys.source(file.path(SS_ROOT, "meta", "meta_methods.R"), envir = globalenv())
ds <- quiet(ss_open_dataset(ss_make_fixture(file.path(tmp, "fx"), n = 600L, K = 3L, m_bg = 2000L, m_null = 60L, n_causal = 5L, reps = 1L, seed = 7L, dosage_noise = 0.05)))
A <- list(cache_dir = file.path(tmp, "cache")); idx <- cmp_test_idx(ds, list()); ids <- ds$variants$variant_id[idx]; D <- ss_dose(ss_read_hap(ds, idx))
run <- function(m, tr, args = list(), upstream = NULL) quiet(ss_run_method(m, ds, tr, 1L, args = utils::modifyList(A, args), upstream = upstream))
pt <- quiet(ss_cmp_probe_table()); has <- function(n) pt$status[pt$tool == n] == "installed"
cat("probe table (recorded once per process):\n"); print(pt[, .(tool, status, version, detail = substr(detail, 1, 70))])
reg <- ss_registry()
not_installed_ok <- function(name, ids_, tr) { st <- vapply(ids_, function(m) run(m, tr)$call$status, ""); ok(all(st == "not_installed"), paste0(name, " is not installed: the runner records not_installed for ", paste(ids_, collapse = ", "))) }
Xall <- cmp_covars(ds, seq_len(ds$n), group_dummies = TRUE); yq <- ss_pheno(ds, "quant", 1L)$y; yb <- ss_pheno(ds, "binary", 1L)$y

# ---------------- plink2 --glm ----------------
if (has("plink2")) {
    r <- run("cmp.plink2.mega", "quant"); x <- r$results[match(ids, variant_id)]
    ref <- t(vapply(seq_along(idx), function(j) summary(lm(yq ~ D[, j] + Xall))$coefficients[2, c(1, 2, 4)], numeric(3)))
    ok(r$call$status == "ok" && r$call$n_ok == length(ids) && max(abs(x$beta - ref[, 1])) < 1e-4 && max(abs(x$se - ref[, 2])) < 1e-4 && max(abs(log(x$p) - log(ref[, 3]))) < 1e-3, "plink2 mega, quantitative: effect (for ALT), SE and p equal lm(y ~ dose + covariates + group indicators)")
    r <- run("cmp.plink2.mega", "binary"); x <- r$results[match(ids, variant_id)]; nf <- x$rule_firth == 0 & x$status == "ok"
    ref <- t(vapply(seq_along(idx), function(j) summary(glm(yb ~ D[, j] + Xall, family = binomial()))$coefficients[2, c(1, 2, 4)], numeric(3)))
    ok(r$call$status == "ok" && sum(nf) > 30 && max(abs(x$beta[nf] - ref[nf, 1])) < 1e-3 && max(abs(log(x$p[nf]) - log(ref[nf, 3]))) < 1e-2, "plink2 mega, binary: effect and p equal glm(binomial) where Firth was not used")
    r <- run("cmp.plink2.strat", "quant"); x <- r$results; k1 <- which(ds$samples$group == "MIX"); X1 <- cmp_covars(ds, k1); b1 <- vapply(seq_along(idx), function(j) coef(lm(yq[k1] ~ D[k1, j] + X1))[2], 0)
    ok(r$call$status == "ok" && all(c("G1", "G2", "G3", "MIX") %in% x$stratum) && all(x$analysis == "stratum") && max(abs(x[stratum == "MIX"][match(ids, variant_id)]$beta - b1)) < 1e-4, "plink2 strat: one analysis per ancestry group; the MIX stratum equals lm on its people")
    hd <- ss_read_hapdose(ds, idx); Dd <- hd$d1 + hd$d2; r <- run("cmp.plink2.mega", "quant", list(dosage = TRUE)); x <- r$results[match(ids, variant_id)]; bd <- vapply(seq_along(idx), function(j) coef(lm(yq ~ Dd[, j] + Xall))[2], 0)
    ok(r$call$status == "ok" && all(grepl("input=dosage", x$rule_other)) && max(abs(x$beta - bd)) < 2e-3, "plink2 with dosage=TRUE reads the dosage set: effects equal lm on the dataset's dosages")
    ok(run("cmp.plink2.mega", "tte")$call$status == "not_applicable", "plink2 has no time-to-event model: not_applicable")
    pl_q <- run("cmp.plink2.mega", "quant")$results[match(ids, variant_id)]; pl_b <- run("cmp.plink2.mega", "binary")$results[match(ids, variant_id)]
} else { for (i in 1:5) skip("plink2 --glm", "plink2 not installed"); not_installed_ok("plink2", c("cmp.plink2.strat", "cmp.plink2.mega"), "quant"); pl_q <- pl_b <- NULL }
agree <- function(x, ref, what, min_cor = 0.9) { o <- x$status == "ok" & ref$status == "ok"; ok(sum(o) > 0.8 * length(ids) && cor(x$beta[o], ref$beta[o]) > min_cor && cor(log(x$p[o]), log(ref$p[o])) > min_cor, what) }

# ---------------- REGENIE ----------------
if (has("regenie") && has("plink2")) {
    r <- run("cmp.regenie.mega", "quant"); x <- r$results[match(ids, variant_id)]; ok(r$call$status == "ok" && r$call$n_ok == length(ids), "REGENIE mega, quantitative: steps 1 and 2 run, every tested variant has a p")
    agree(x, pl_q, "REGENIE quantitative: effects (for ALT) and p-values follow plink2's on the same data")
    r <- run("cmp.regenie.mega", "binary"); x <- r$results[match(ids, variant_id)]; ok(r$call$status == "ok" && all(x$rule_firth %in% 0:1), "REGENIE mega, binary (--bt --firth --approx): runs; rule_firth is recorded")
    agree(x, pl_b, "REGENIE binary: effects and p-values follow plink2's")
    r <- run("cmp.regenie.mega", "tte")
    if (grepl("t2e=yes", pt$detail[pt$tool == "regenie"])) ok(r$call$status == "ok" && r$call$n_ok > 0.9 * length(ids), "REGENIE mega, time to event (--t2e, this version supports it): runs") else ok(r$call$status == "not_applicable", "REGENIE without --t2e: not_applicable for time to event")
    r <- run("cmp.regenie.strat", "quant"); ok(r$call$status == "ok" && length(unique(r$results$stratum)) == 4L, "REGENIE strat, quantitative: one analysis per ancestry group")
    r <- run("cmp.regenie.mega", "quant", list(dosage = TRUE)); ok(r$call$status == "ok" && all(grepl("input=dosage", r$results$rule_other)), "REGENIE with dosage=TRUE: step 2 reads the dosage .pgen")
} else { for (i in 1:7) skip("REGENIE", "regenie (or plink2) not installed"); if (!has("regenie")) not_installed_ok("regenie", c("cmp.regenie.strat", "cmp.regenie.mega"), "quant") }

# ---------------- GCTA fastGWA ----------------
if (has("fastgwa")) {
    r <- run("cmp.fastgwa.mega", "quant"); x <- r$results[match(ids, variant_id)]; ok(r$call$status == "ok" && r$call$n_ok == length(ids) && all(grepl("model=", x$rule_other)), "fastGWA mega, quantitative: runs with the sparse pedigree GRM")
    if (!is.null(pl_q)) agree(x, pl_q, "fastGWA quantitative: effects and p-values follow plink2's") else skip("fastGWA against plink2", "plink2 not installed")
    r <- run("cmp.fastgwa.mega", "binary"); x <- r$results[match(ids, variant_id)]; ok(r$call$status == "ok" && all(!is.na(x$p_base[x$status == "ok"])), "fastGWA-GLMM mega, binary: runs; P_noSPA kept as p_base")
    r <- run("cmp.fastgwa.strat", "quant"); ok(r$call$status == "ok" && all(r$results[variant_id != "*", .N, by = stratum]$N == length(ids)), "fastGWA strat, quantitative: every stratum analysed (linear regression where a stratum has no related pair)")
} else { for (i in 1:4) skip("GCTA fastGWA", "gcta64 not installed"); not_installed_ok("fastGWA", c("cmp.fastgwa.strat", "cmp.fastgwa.mega"), "quant") }

# ---------------- Tractor ----------------
if (has("tractor")) {
    r <- run("cmp.tractor.la", "quant"); x <- r$results; h <- ss_read_hap(ds, idx); ad <- ss_anc_dose(h, 3L); hc <- ss_hapcount(h, 3L); Xc <- cmp_covars(ds, seq_len(ds$n))
    ref <- t(vapply(seq_along(idx), function(j) coef(lm(yq ~ hc[[1]][, j] + hc[[2]][, j] + ad[[1]][, j] + ad[[2]][, j] + ad[[3]][, j] + Xc))[4:6], numeric(3)))
    got <- vapply(1:3, function(k) x[test == paste0("anc", k)][match(ids, variant_id)]$beta, numeric(length(ids)))
    ok(r$call$status == "ok" && all(x$analysis == "la") && identical(sort(unique(x$test)), c("acat", "anc1", "anc2", "anc3")) && max(abs(got - ref), na.rm = TRUE) < 1e-4, "Tractor (run_tractor.R), quantitative: per-background effects equal lm(y ~ hapcounts + per-background doses + covariates)")
    r <- run("cmp.tractor.la", "binary"); ok(r$call$status == "ok" && r$call$n_ok > 0.9 * 4 * length(ids), "Tractor, binary (logistic): runs")
    ok(run("cmp.tractor.la", "tte")$call$status == "not_applicable", "Tractor has no time-to-event model: not_applicable")
} else { for (i in 1:3) skip("Tractor", "run_tractor.R not found (SS_TOOL_RUN_TRACTOR_PY)"); not_installed_ok("Tractor", "cmp.tractor.la", "quant") }

# ---------------- MR-MEGA (and the meta layer on real stratum results) ----------------
up <- if (has("plink2")) run("cmp.plink2.strat", "quant")$results else NULL
if (has("mrmega") && !is.null(up)) {
    r <- run("meta.mrmega", "quant", upstream = up); x <- r$results
    ok(r$call$status == "ok" && r$call$method_id == "meta.mrmega@cmp.plink2.strat" && identical(sort(unique(x$test)), c("mrmega", "mrmega_het_anc", "mrmega_het_res")) && all(x$status == "ok") && all(x[test == "mrmega"]$df == 2) && all(grepl("pc_axes=1", x$rule_other)), "MR-MEGA 4 strata: one axis, association test on 2 df, both heterogeneity tests")
    r <- run("meta.mrmega", "quant", list(pcs = 1), upstream = up[stratum != "G3"]); ok(r$call$status == "not_applicable", "MR-MEGA with 3 strata: not_applicable")
} else for (i in 1:2) skip("MR-MEGA", "MR-MEGA (or plink2 for the stratum results) not installed")
if (!is.null(up)) { mg <- run("cmp.plink2.mega", "quant")$results
    st <- vapply(c("meta.fe", "meta.re2"), function(m) run(m, "quant", upstream = up)$call$status, ""); s2 <- run("meta.megare2", "quant", upstream = list(strat = up, mega = mg))$call$status
    ok(all(st == "ok") && s2 == "ok", "meta.fe, meta.re2 and meta.megare2 on real plink2 stratum / mega results: tables pass the contract's validator")
} else skip("meta layer on real stratum results", "plink2 not installed")

# ---------------- the tools that could not be installed where this test was written ----------------
others <- list(saige = list("SAIGE", c("cmp.saige.strat", "cmp.saige.mega"), "quant"), gate = list("GATE", c("cmp.gate.strat", "cmp.gate.mega"), "tte"), spacox = list("SPACox", c("cmp.spacox.strat", "cmp.spacox.mega"), "tte"),
               gwasurvivr = list("gwasurvivr", c("cmp.gwasurvivr.strat", "cmp.gwasurvivr.mega"), "tte"), genesis = list("GENESIS", c("cmp.genesis.strat", "cmp.genesis.mega"), "quant"), gmmat = list("GMMAT", c("cmp.gmmat.strat", "cmp.gmmat.mega"), "quant"),
               bolt = list("BOLT-LMM", c("cmp.bolt.strat", "cmp.bolt.mega"), "quant"), tractormix = list("Tractor-Mix", "cmp.tractormix.la", "quant"), felix = list("FELIX", "cmp.felix.la", "quant"))
for (nm in names(others)) { o <- others[[nm]]; mega <- o[[2]][length(o[[2]])]
    if (has(nm)) { r <- run(mega, o[[3]]); ok(r$call$status == "ok" && r$call$n_ok > 0.5 * length(ids), paste0(o[[1]], " (", mega, ", ", o[[3]], "): REALLY RUN here; table passes the contract's validator (status ", r$call$status, ")"))
        if (r$call$status == "ok" && !is.null(pl_q) && o[[3]] == "quant" && !grepl("\\.la$", mega)) agree(r$results[match(ids, variant_id)], pl_q, paste0(o[[1]], ": effects and p-values follow plink2's"), 0.8)
    } else { skip(paste0(o[[1]], " real run"), paste0("not installed: ", substr(pt$detail[pt$tool == nm], 1, 90))); st <- vapply(o[[2]], function(m) run(m, o[[3]])$call$status, ""); ok(all(st == "not_installed"), paste0(o[[1]], " is not installed: the runner records not_installed for ", paste(o[[2]], collapse = ", "))) }
}
finish()
