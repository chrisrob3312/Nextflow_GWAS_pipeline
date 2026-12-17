#!/usr/bin/env Rscript
# simstudy/report/tests/test_report.R: tests of the summaries, plots and write-up on SYNTHETIC result tables whose
# type I error, lambda, power and inflation are known (tests/synth.R). No model is fitted and no real data is read.
#   Rscript simstudy/report/tests/test_report.R [--keep] [--tmp <dir>] [--help]
# Prints one line per check and "N passed, M failed"; exits 1 when any check failed.
argv <- commandArgs(TRUE)
if (any(argv %in% c("-h", "--help"))) { cat("Rscript simstudy/report/tests/test_report.R [--keep] [--tmp <dir>]\n  tests of simstudy/report/ on synthetic result tables (about 3 minutes)\n  --keep       keep the temporary run directories\n  --tmp <dir>  put them under <dir> [a temporary directory]\n  exit 1 on any failure\n"); quit(status = 0) }
keep <- "--keep" %in% argv; tmp_arg <- if ("--tmp" %in% argv) argv[which(argv == "--tmp") + 1L] else NA_character_
bad <- setdiff(argv, c("--keep", "--tmp", tmp_arg)); if (length(bad) || ("--tmp" %in% argv && is.na(tmp_arg))) { message("ERROR: unexpected argument(s): ", paste(bad, collapse = " ")); quit(status = 2) }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
RP <- normalizePath(file.path(here, "..")); SS_ROOT <- normalizePath(file.path(RP, ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(RP, "report_lib.R")); source(file.path(here, "synth.R"))
suppressPackageStartupMessages(library(data.table))
npass <- 0L; nfail <- 0L
ok <- function(cond, what) { if (isTRUE(cond)) { npass <<- npass + 1L; cat("ok    ", what, "\n") } else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n") } }
tmp <- if (is.na(tmp_arg)) tempfile("rp_test_") else file.path(tmp_arg, sprintf("rp_test_%d", Sys.getpid())); dir.create(tmp, recursive = TRUE)
# (on.exit() does nothing at the top level of a script: the folder is removed explicitly at the end)
rs <- function(script, ...) { out <- suppressWarnings(system2("Rscript", c(shQuote(file.path(RP, script)), ...), stdout = TRUE, stderr = TRUE)); st <- attr(out, "status"); list(status = if (is.null(st)) 0L else st, out = paste(out, collapse = "\n")) }
contract <- function(sdir) { out <- suppressWarnings(system2("Rscript", c(shQuote(file.path(SS_ROOT, "tests", "contract_test.R")), "--summary_dir", shQuote(sdir)), stdout = TRUE, stderr = TRUE)); is.null(attr(out, "status")) && any(grepl("0 failed", out)) }
rd <- function(run, name) { f <- file.path(run, "summary", name); if (!file.exists(f)) return(NULL); fread(f, sep = "\t", quote = "", na.strings = "NA") }
near <- function(x, y, tol) length(x) == length(y) && length(x) > 0 && all(is.finite(x)) && all(abs(x - y) <= tol)

# ---- 1. command lines ----------------------------------------------------------------------------------------------
for (s in c("summarise.R", "plots.R", "report.R")) {
    h <- rs(s, "--help"); ok(h$status == 0 && grepl("--run_dir", h$out, fixed = TRUE), paste(s, "--help exits 0 and lists --run_dir"))
    ok(rs(s)$status != 0, paste(s, "without --run_dir exits non-zero"))
    ok(rs(s, "--run_dir", shQuote(file.path(tmp, "no_such_run")))$status != 0, paste(s, "on a run directory that does not exist exits non-zero"))
}

# ---- 2. the standard synthetic run: known values are recovered -----------------------------------------------------
run <- file.path(tmp, "run"); invisible(rp_make_synth(run, seed = 1))
r <- rs("summarise.R", "--run_dir", shQuote(run), "--workers", "2"); ok(r$status == 0, "summarise.R runs on the synthetic study"); if (r$status != 0) cat(r$out, "\n")
ok(contract(file.path(run, "summary")), "contract_test.R --summary_dir passes on the summaries")
t1 <- rd(run, "type1.tsv"); lam <- rd(run, "lambda.tsv"); pw <- rd(run, "power.tsv"); pm <- rd(run, "power_matched.tsv"); cal <- rd(run, "calibration.tsv")
b <- t1[method_id == "eng.mega.base" & test == "total"]
ok(nrow(b[alpha == 0.05]) == 10 && all(b[alpha == 0.05, n_reject / n_tests] == 0.05) && all(b[alpha == 0.01, n_reject / n_tests] == 0.01) && all(b[alpha == 1e-3, n_reject / n_tests] == 1e-3), "exact method: type I error is exactly 0.05, 0.01 and 0.001 in every cell and trait")
ok(all(b[alpha %in% c(0.05, 0.01, 1e-3), ci_lo <= alpha & alpha <= ci_hi]) && all(b[alpha == 0.05, resolvable] == 1) && all(b[alpha == 5e-8, resolvable] == 0), "its intervals cover the nominal level; 5e-8 is marked not resolvable")
ok(near(lam[method_id == "eng.mega.base" & quantile == 0.5, lambda], rep(1, 10), 0.01), "exact method: median lambda = 1 (within 0.01)")
ok(near(pw[method_id == "eng.mega.base" & alpha == 5e-8, power], rep(0.6, 10), 1e-12), "exact method: power at 5e-8 is exactly the planted 0.6")
ok(all(pw[, ci_lo <= power & power <= ci_hi]) && all(t1[n_tests > 0, ci_lo <= rate & rate <= ci_hi]), "every rate lies inside its own interval")
infl <- t1[method_id == "cmp.plink2.mega" & cell_id == "c00003" & alpha == 0.05]
ok(near(infl$rate, rep(2 * pnorm(-qnorm(0.975) / 1.3), 2), 0.012), "inflated comparator: type I at 0.05 recovers the planted 0.132 (within 0.012)")
ok(near(lam[method_id == "cmp.plink2.mega" & cell_id == "c00003" & quantile == 0.5, lambda], rep(1.69, 2), 0.12), "inflated comparator: median lambda recovers the planted 1.69 (within 0.12)")
fl <- cal[method_id == "cmp.plink2.mega" & cell_id == "c00003" & alpha == 1e-3]
ok(nrow(fl) == 2 && all(fl$flag == "above"), "inflated comparator is flagged 'above' where relatives are present")
ok(all(cal[method_id == "cmp.plink2.mega" & cell_id %in% c("c00002", "c00005") & alpha == 1e-3, flag] != "above") && all(cal[method_id == "eng.mega.base" & alpha == 0.05, flag] == "inside"), "and is not flagged where there are none; the exact method is 'inside' everywhere")
ok(all(cal[method_id == "eng.mega.double" & cell_id == "c00003" & alpha == 1e-3, flag] == "above"), "stacked negative control is flagged 'above'")
nomi <- pw[cell_id == "c00003" & alpha == 1e-3 & method_id %in% c("cmp.plink2.mega", "cmp.genesis.mega"), .(method_id, trait, nominal = power)]
mat <- pm[cell_id == "c00003" & alpha == 1e-3 & method_id %in% c("cmp.plink2.mega", "cmp.genesis.mega"), .(method_id, trait, matched = power)]
cmpw <- dcast(merge(nomi, mat, by = c("method_id", "trait")), trait ~ method_id, value.var = c("nominal", "matched"))
ok(nrow(cmpw) == 2 && all(cmpw$nominal_cmp.plink2.mega > cmpw$nominal_cmp.genesis.mega), "inflated comparator WINS on nominal power")
ok(nrow(cmpw) == 2 && all(cmpw$matched_cmp.plink2.mega < cmpw$matched_cmp.genesis.mega) && mean(cmpw$matched_cmp.genesis.mega - cmpw$matched_cmp.plink2.mega) > 0.1, "and LOSES at matched type I error in both traits (by more than 0.1 on average)")
ok(near(pm[method_id == "cmp.genesis.mega" & alpha == 1e-3, power], pw[method_id == "cmp.genesis.mega" & alpha == 1e-3][pm[method_id == "cmp.genesis.mega" & alpha == 1e-3], on = c("cell_id", "trait"), power], 0.08), "calibrated comparator: matched power = nominal power (within 0.08)")
ef <- rd(run, "effect.tsv")
ok(all(ef[method_id == "eng.mega.base", coverage95 > 0.9 & coverage95 < 0.995]), "effect estimates: coverage of the exact method is about 95 %")
bi <- ef[method_id == "eng.la.base" & test == "anc3", mean(bias)]; bo <- ef[method_id == "eng.la.base" & test %in% c("anc1", "anc2"), mean(abs(bias))]
ok(abs(bi - 0.05) < 0.01 && bo < 0.02, "effect estimates: the planted bias of 0.05 in background 3 is recovered, none in 1 and 2")
pr <- rd(run, "paired.tsv")
ok(all(pr[method_id == "eng.mega.melded" & cell_id %in% c("c00002", "c00005") & set == "null", max_abs_diff] == 0) && all(pr[method_id == "eng.mega.melded" & cell_id == "c00003" & set == "null", max_abs_diff] > 0), "paired differences: melded = base where nothing is to correct, differs elsewhere")
red <- rd(run, "reduction.tsv"); flt <- rd(run, "fault.tsv")
ok(all(red[check_id == "clean.melded" & method_id == "eng.mega.melded", verdict] == "pass") && all(red[check_id == "clean.melded" & method_id == "eng.la.melded", verdict] == "fail_changes_p"), "clean control: passes for the version that changes nothing, fails for one that changes p")
ok(all(red[check_id == "clean.spa", verdict] == "not_run"), "clean control of a feature that was not run says not_run")
ok(all(flt[check_id %in% c("fault.no_relatives", "fault.double"), verdict] == "fault_detected") && all(flt[check_id == "fault.base_rare", verdict] == "fault_not_detected"), "planted faults: detected for the two inflated methods, reported as NOT detected where nothing was planted")
sb <- rd(run, "scoreboard.tsv"); st <- function(m) unique(sb[method_id == m, state])
ok(identical(st("cmp.regenie.mega"), "not_installed") && identical(st("cmp.gate.mega"), "not_applicable") && identical(st("cmp.saige.mega"), "failed") && "not_run" %in% sb$state, "scoreboard: not installed, not applicable, failed and not run are kept apart")
ok(all(c("too_few_nulls") %in% st("cmp.plink2.mega")) && "too_few_nulls" %in% st("eng.mega.double") && all(st("cmp.genesis.mega") %in% c("pass", "fail_conservative", "too_few_nulls")) && !any(c("fail_inflated", "too_few_nulls") %in% st("eng.mega.base")), "scoreboard: the inflated methods are outside nominal (too few nulls here to call a FAIL), the exact one never")
sbi <- sb[method_id %in% c("cmp.plink2.mega", "eng.mega.double") & block == "fam_share"]
ok(nrow(sbi) == 4 && all(sbi$state == "too_few_nulls") && all(sbi$n_null_x_alpha < 20) && all(sbi$ci_lo > 1), "scoreboard: inflated tiles on fewer than 20 expected null rejections are 'too_few_nulls', not FAIL (interval above 1)")
ok("n_null_x_alpha" %in% names(sb) && !any(grepl("^fail", sb$state) & !is.na(sb$n_null_x_alpha) & sb$n_null_x_alpha < 20), "scoreboard: no FAIL tile rests on fewer than 20 expected null rejections")
vdp <- rd(run, "verdict.tsv")[rule == "R1 false positives (pooled)" & method_id == "cmp.plink2.mega"]; ok("fail_inflated" %in% vdp$verdict, "pass rule 1 itself still fails the inflated comparator (the tile rule touches only the scoreboard)")
R0 <- rp_read_rules(); mkj <- function(n) data.table(method_id = "m", trait = "quant", mode = "A", analysis = "mega", test = "total", alpha = SS_ALPHAS, n_tests = n, n_reject = round(5 * SS_ALPHAS * n), n_clusters = 1, sx2 = 0, sxn = 0, sn2 = n^2)
K5t <- c("method_id", "trait", "mode", "analysis", "test")
ok(identical(rp_judge(mkj(600), K5t, R0)$verdict, "fail_inflated") && identical(rp_judge(mkj(600), K5t, R0, fail_min_expected = 20)$verdict, "too_few_nulls") && identical(rp_judge(mkj(4000), K5t, R0, fail_min_expected = 20)$verdict, "fail_inflated"),
   "tile rule: 5x inflation on 600 nulls (6 expected at 0.01) is too_few_nulls, on 4,000 nulls (40 expected) FAIL; rule 1 alone fails both")
tf <- file.path(tmp, "old_rules.tsv"); ss_fwrite(attr(R0, "table")[key != "type1.fail_min_expected"], tf); ok(identical(rp_read_rules(tf)$type1.fail_min_expected, 20), "a rules file without type1.fail_min_expected (older snapshot) gets the default 20")
vd <- rd(run, "verdict.tsv"); info <- rd(run, "summary_info.tsv"); cc <- rd(run, "cutoff_check.tsv"); rt <- rd(run, "runtime.tsv"); ch <- rd(run, "choice.tsv")
ok(nrow(vd) > 0 && all(c("rule", "verdict", "provisional") %in% names(vd)) && any(vd$provisional == 1, na.rm = TRUE), "verdict table is written and marks verdicts read at a coarser level as provisional")
ok(info[key == "pass_rules_before_results", value] == "yes" && nchar(info[key == "pass_rules_md5", value]) == 32, "the rules file is recorded (md5) as fixed before the results")
ok(nrow(cc) == 8 && all(cc$verdict == "pass") && identical(as.numeric(sort(unique(cc[grepl("#", method_id), cutoff]))), c(1, 2, 3)), "rule-cutoff check: three sweep cutoffs read, no step at any of them")
ok(nrow(rt) > 0 && all(rt[n_ok > 0, is.finite(sec_median) & sec_median > 0]) && all(rt[n_ok == 0, is.na(sec_median)]), "runtime per method is written; none is given for calls that did not run")
ok(!is.null(ch) && !any(grepl("#", ch$feature)) && ch[feature == "double", candidate] == 0, "choice table: sweep ids are not versions, the stacked control is never a candidate")

# ---- 3. memory-bounded reading gives the same tables ---------------------------------------------------------------
run2 <- file.path(tmp, "run_chunks"); invisible(rp_make_synth(run2, seed = 1))
r <- rs("summarise.R", "--run_dir", shQuote(run2), "--chunk_rows", "1000"); ok(r$status == 0, "summarise.R runs with 1,000-row chunks"); if (r$status != 0) cat(r$out, "\n")
same <- vapply(c("type1.tsv", "lambda.tsv", "power.tsv", "power_matched.tsv", "effect.tsv", "rules.tsv", "paired.tsv", "cutoff.tsv", "verdict.tsv", "scoreboard.tsv", "reduction.tsv", "fault.tsv", "direction.tsv", "power_pattern.tsv", "claims.tsv"), function(f) isTRUE(all.equal(rd(run, f), rd(run2, f), tolerance = 1e-9)), TRUE)
ok(all(same), paste0("small chunks give the same tables as one chunk", if (!all(same)) paste0(" (differ: ", paste(names(same)[!same], collapse = ", "), ")") else ""))
r <- rs("summarise.R", "--run_dir", shQuote(run2), "--cell_id", "c00002", "--force"); ok(r$status == 0 && file.exists(file.path(run2, "summary", "cells", "c00002", "type1.tsv")), "--cell_id summarises one cell")
r <- rs("summarise.R", "--run_dir", shQuote(run2), "--merge_only"); ok(r$status == 0 && isTRUE(all.equal(rd(run, "type1.tsv"), rd(run2, "type1.tsv"), tolerance = 1e-9)), "--merge_only rebuilds the same study tables")

# ---- 4. plots and write-up -----------------------------------------------------------------------------------------
r <- rs("plots.R", "--run_dir", shQuote(run), "--alpha_power", "1e-3"); ok(r$status == 0, "plots.R runs"); if (r$status != 0) cat(r$out, "\n")
pl <- if (file.exists(file.path(run, "plots", "plots.tsv"))) fread(file.path(run, "plots", "plots.tsv"), sep = "\t", quote = "") else data.table(file = character(0), drawn = integer(0), note = character(0))
dr <- pl[drawn == 1]
ok(nrow(dr) >= 30 && all(file.exists(file.path(run, "plots", dr$file))) && all(file.exists(file.path(run, "plots", sub("\\.png$", ".pdf", dr$file)))) && all(file.size(file.path(run, "plots", dr$file)) > 5000), sprintf("every figure listed as drawn exists as PNG and PDF (%d figures)", nrow(dr)))
kinds <- c("scoreboard", "power_vs", "type1_vs", "qq", "feature_ladder", "ladder__", "rule_sweep", "meta_layer", "runtime")
ok(all(vapply(kinds, function(k) any(grepl(paste0("^", k), dr$file)), TRUE)), "all nine kinds of figure are drawn")
ok(nrow(pl[drawn == 0]) > 0 && all(nzchar(pl[drawn == 0, note])), "figures that could not be drawn are listed with the reason")
r <- rs("report.R", "--run_dir", shQuote(run)); ok(r$status == 0 && file.exists(file.path(run, "report", "REPORT.md")), "report.R writes REPORT.md"); if (r$status != 0) cat(r$out, "\n")
md <- if (file.exists(file.path(run, "report", "REPORT.md"))) readLines(file.path(run, "report", "REPORT.md")) else ""
ok(sum(grepl("^## ", md)) >= 10 && any(grepl("not shown", md, ignore.case = TRUE)) && any(grepl("fault_detected", md)) && any(grepl("not_installed", md)), "REPORT.md has its sections, the verdicts, the not-installed methods and 'what is not shown'")
fg <- grep("^\\*\\*Figure", md); ok(length(fg) == nrow(dr) && all(grepl("^- ", md[fg + 4L])) && all(grepl("^- ", md[fg + 5L])), "every drawn figure is in the write-up with a two-line reading")
ok(nzchar(Sys.which("pandoc")) == file.exists(file.path(run, "report", "REPORT.html")), "REPORT.html is written exactly when pandoc is present")

# ---- 4b. the correction ladder: one coloured line per rung, labels from rungs.tsv or the method ids ------------------
rf <- file.path(here, "rungs_fixture.tsv"); lad <- function() fread(file.path(run, "plots", "data", "ladder__quant__A__fam_share.tsv"), sep = "\t", quote = "")
r <- rs("plots.R", "--run_dir", shQuote(run), "--kinds", "ladder", "--rungs", shQuote(rf), "--alpha_power", "1e-3"); ok(r$status == 0, "plots.R --kinds ladder --rungs <fixture> runs"); if (r$status != 0) cat(r$out, "\n")
pl2 <- fread(file.path(run, "plots", "plots.tsv"), sep = "\t", quote = "")
ok(all(c("ladder__quant__A__fam_share.png", "ladder__binary__B__maf.png") %in% pl2[drawn == 1, file]) && any(pl2$kind == "qq"), "ladder: one figure per trait x mode x situation factor (fam_share, maf); a partial run keeps the other figures listed")
l1 <- unique(lad()[, .(label, kind, colour, linetype, source)])
ok(setequal(l1$label, c("R0 base", "R6 melded", "X stacked twice (negative control)")) && l1[label == "R0 base", colour] == "#000000" && l1[label == "R6 melded", colour] == RP_RUNG_PAL[7] &&
   l1[label == "R6 melded", linetype] == "solid" && l1[kind == "addon", label] == "X stacked twice (negative control)" && l1[kind == "addon", linetype] == "22" && all(l1$source == "rungs.tsv"),
   "ladder with rungs.tsv: labels R0 / R6 from the file, colour fixed by rung order (R6 keeps the 7th colour though R1-R5 did not run), the add-on dashed")
fp <- lad()[grepl("^False", panel)]; ok(nrow(fp) == 9 && all(fp[label == "R0 base", abs(y - 1) < 0.05]) && fp[label == "X stacked twice (negative control)" & x == 0.5, y] > 3, "ladder: false positives per rung and step on the same graph (base at 1, the stacked control far above where relatives exist)")
r <- rs("plots.R", "--run_dir", shQuote(run), "--kinds", "ladder", "--rungs", "none", "--alpha_power", "1e-3"); l2 <- unique(lad()[, .(label, kind, colour, linetype, source)])
ok(r$status == 0 && setequal(l2$label, c("base", "melded", "double")) && l2[label == "melded", kind] == "rung" && l2[label == "double", linetype] == "22" && l2[label == "base", colour] == "#000000" && all(l2$source == "method id"),
   "ladder without rungs.tsv: labels are the method-id words, base / melded rungs, double an add-on (dashed)")
rt0 <- rp_rung_table(c("base", "melded", "r5_small+fix"), rp_read_rungs(rf))
ok(nrow(rt0) == 3 && rt0[feature_set == "r5_small+fix", kind] == "addon" && rt0[feature_set == "r5_small+fix", label] == "r5_small+fix" && grepl("not in rungs.tsv", rt0[feature_set == "r5_small+fix", source]) &&
   rp_feature("eng.la.r5_small+fix") == "r5_small+fix" && rp_reference_id("meta.fe@eng.strat.r5_small+fix#c1") == "meta.fe@eng.strat.base", "rung table: a feature not in rungs.tsv is a labelled add-on; engine ids with digits, _ or + are read")
# the engine's own lib/rungs.tsv (feature, rung, label, kind rung|addon|test|control, present, what) is read as it is
re <- rp_read_rungs(RP_RUNGS_DEFAULT); rte <- rp_rung_table(c("base", "spa", "gatevar", "firth", "melded", "robust", "double", "lagakos"), re)
ok(nrow(rte) == 8 && !anyDuplicated(rte$label) && rte[feature_set == "base", colour] == "#000000" && rte[feature_set == "melded", colour] == RP_RUNG_PAL[7] &&
   rte[feature_set == "gatevar", colour] == rte[feature_set == "firth", colour] && rte[feature_set == "gatevar", shape] != rte[feature_set == "firth", shape] &&
   grepl("gatevar", rte[feature_set == "gatevar", label]) && all(rte[feature_set %in% c("robust", "double", "lagakos"), kind] == "addon") &&
   all(rte[feature_set %in% c("robust", "double", "lagakos"), linetype] == "22") && identical(rte[kind == "rung", feature_set], c("base", "spa", "gatevar", "firth", "melded")),
   "lib/rungs.tsv (engine layout): rung colour by rung number (R5 features share one, told apart by symbol and label), R6 melded the 7th colour, test / control rows dashed add-ons")
# ladder faults seen on the tiny5 run: a dashed add-on drew in a rung's colour (negative control = R1 orange); the tte
# subtitle named robust, whose situation rows are quant / mrd only
ok(!length(intersect(RP_ADDON_PAL, RP_RUNG_PAL)) && !any(rte[kind == "addon", colour] %in% rte[kind == "rung", colour]), "ladder: add-on colours share none with the rung colours")
sft <- rp_situation_factors(rp_read_controls(), "tte"); sfq <- rp_situation_factors(rp_read_controls(), "quant")
ok(!grepl("robust", sft[factor == "fam_share", features]) && grepl("gatevar", sft[factor == "fam_share", features]) && grepl("robust", sfq[factor == "fam_share", features]) && !grepl("gatevar", sfq[factor == "fam_share", features]),
   "ladder subtitle: the situation list is the trait's own (tte: gatevar, no robust; quant: robust, no gatevar)")
# every engine feature of the registry has a situation row in controls.tsv and a figure name in plots.R
efeat <- setdiff(unique(rp_feature(grep("^eng\\.", ss_registry()$method_id, value = TRUE))), c("base", "double", "acat")); ctl <- rp_read_controls()
fn <- paste(readLines(file.path(RP, "plots.R")), collapse = "\n")
ok(all(efeat %in% ctl[kind == "situation"]$feature) && all(vapply(c(efeat, "base", "double", "lagakos"), function(f) grepl(paste0("\\b", f, " = \"Engine: "), fn), logical(1))),
   "every engine feature but acat (robust included) has a situation row in controls.tsv and a FEAT_NAME label in plots.R (lagakos too)")
bad <- file.path(tmp, "bad_rungs.tsv"); writeLines(c("feature_set\tlabel\torder\tkind", "base\tR0\t0\tstep"), bad)
r <- rs("plots.R", "--run_dir", shQuote(run), "--kinds", "ladder", "--rungs", shQuote(bad)); ok(r$status != 0 && grepl("kind rung or addon", r$out), "a rungs.tsv with an unknown kind stops plots.R and says why")

# ---- 5. inputs with nothing in them: no crash, and the tables say so -----------------------------------------------
whole <- function(run, label, expect) {
    r1 <- rs("summarise.R", "--run_dir", shQuote(run)); r2 <- rs("plots.R", "--run_dir", shQuote(run)); r3 <- rs("report.R", "--run_dir", shQuote(run), "--no_html")
    ok(r1$status == 0 && r2$status == 0 && r3$status == 0, paste0(label, ": summarise, plots and report all exit 0")); if (r1$status || r2$status || r3$status) cat(r1$out, r2$out, r3$out, sep = "\n")
    ok(contract(file.path(run, "summary")), paste0(label, ": the summaries still pass the contract test"))
    md <- if (file.exists(file.path(run, "report", "REPORT.md"))) paste(readLines(file.path(run, "report", "REPORT.md")), collapse = "\n") else ""
    ok(grepl(expect, md), paste0(label, ": REPORT.md says so ('", expect, "')"))
}
strip <- function(run, st = NULL) { unlink(list.files(file.path(run, "results"), "results\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE))
    for (f in list.files(file.path(run, "results"), "calls\\.tsv$", recursive = TRUE, full.names = TRUE)) { if (is.null(st)) unlink(f) else { d <- fread(f, sep = "\t", quote = ""); d[, `:=`(status = st, n_rows = 0L, n_ok = 0L)]; ss_fwrite(d, f) } } }
e1 <- file.path(tmp, "empty"); invisible(rp_make_synth(e1, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); unlink(file.path(e1, "results"), recursive = TRUE); unlink(file.path(e1, "data"), recursive = TRUE)
whole(e1, "grid only, nothing simulated", "No (method|result)")
ok(nrow(rd(e1, "type1.tsv")) == 0 && all(rd(e1, "cells.tsv")$blocks_analysed == 0) && all(rd(e1, "scoreboard.tsv")$state == "not_run"), "grid only: empty type I table, 0 blocks analysed, every method not_run")
e2 <- file.path(tmp, "failed"); invisible(rp_make_synth(e2, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); strip(e2, "failed:boom")
whole(e2, "every call failed", "failed")
ok(nrow(rd(e2, "type1.tsv")) == 0 && all(rd(e2, "status.tsv")$status == "failed:boom") && all(rd(e2, "scoreboard.tsv")$state %in% c("failed", "not_run")) && "failed" %in% rd(e2, "scoreboard.tsv")$state, "every call failed: status and scoreboard say failed, no rate is invented")
e3 <- file.path(tmp, "notinst"); invisible(rp_make_synth(e3, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); strip(e3, "not_installed")
whole(e3, "nothing installed", "not_installed")
pl3 <- fread(file.path(e3, "plots", "plots.tsv"), sep = "\t", quote = ""); ok(pl3[kind == "scoreboard", drawn] == 1 && file.exists(file.path(e3, "plots", "scoreboard.png")), "nothing installed: the scoreboard figure is still drawn (all 'not installed')")
ok(all(rd(e3, "scoreboard.tsv")$state %in% c("not_installed", "not_run")) && "not_installed" %in% rd(e3, "scoreboard.tsv")$state && !any(grepl("^fail", rd(e3, "scoreboard.tsv")$state)), "nothing installed: scoreboard says not_installed, never fail")
e4 <- file.path(tmp, "nodata"); invisible(rp_make_synth(e4, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); unlink(file.path(e4, "data", "c00001", "b001", "truth.tsv")); unlink(list.files(file.path(e4, "results", "c00002", "b001"), "results\\.tsv\\.gz$", full.names = TRUE)[1])
whole(e4, "a block without its truth table, a missing result table", "could not be read|not read")
nt <- rd(e4, "notes.tsv"); ok(!is.null(nt) && any(nt$cell_id == "c00001") && nrow(rd(e4, "type1.tsv")[cell_id == "c00003"]) > 0 && nrow(rd(e4, "type1.tsv")[cell_id == "c00001"]) == 0, "missing truth table: the block is skipped with a note, the other cells are summarised")
e5 <- file.path(tmp, "nogrid"); invisible(rp_make_synth(e5, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); unlink(file.path(e5, "grid.tsv"))
whole(e5, "no grid.tsv", "grid")
ok(nrow(rd(e5, "type1.tsv")) > 0 && all(rd(e5, "reduction.tsv")$verdict == "no_grid") && all(rd(e5, "fault.tsv")$verdict == "no_grid"), "no grid.tsv: rates are still summarised; the clean-control and planted-fault checks say no_grid instead of guessing the cells")
e6 <- file.path(tmp, "badrules"); invisible(rp_make_synth(e6, m_null = 200, m_causal = 10, blocks = 1, reps = 1)); pr0 <- fread(file.path(RP, "pass_rules.tsv"), sep = "\t", quote = "", colClasses = "character"); ss_fwrite(pr0[key != "type1.alpha_main"], file.path(e6, "rules.tsv"))
r <- rs("summarise.R", "--run_dir", shQuote(e6), "--pass_rules", shQuote(file.path(e6, "rules.tsv"))); ok(r$status != 0 && grepl("type1.alpha_main", r$out, fixed = TRUE), "a rules file without a needed key stops the run and names the key")
r <- rs("plots.R", "--run_dir", shQuote(e6)); ok(r$status != 0 && grepl("summar", r$out), "plots.R before summarise.R stops and says to summarise first")

# ---- 6. read-outs with known answers: directional power, shared vs specific power, level-2 claims, marginal truth ---------
ro <- file.path(tmp, "readouts"); dir.create(ro); invisible(rp_make_synth_readouts(ro, marginal = TRUE))
r <- rs("summarise.R", "--run_dir", shQuote(ro)); ok(r$status == 0, "summarise.R runs on the hand-set read-out fixture"); if (r$status != 0) cat(r$out, "\n")
a4 <- function(d) d[abs(alpha - 1e-4) < 1e-12]
dt_ <- a4(rd(ro, "direction.tsv"))[test == "total"]
ok(nrow(dt_) == 1 && dt_$n_tests == 40 && dt_$n_reject == 30 && dt_$n_right_sign == 27 && dt_$n_wrong_sign == 3 && near(dt_$dir_power, 0.675, 1e-12) && near(dt_$sign_error, 0.1, 1e-12), "direction: total test, 30 of 40 rejected, 3 wrong-signed: directional power 0.675, sign-error rate 0.1")
d3 <- a4(rd(ro, "direction.tsv"))[test == "anc3"]; ok(nrow(d3) == 1 && d3$n_tests == 20 && d3$n_wrong_sign == 4 && near(d3$sign_error, 0.2, 1e-12), "direction: anc3 counts only the 20 backgrounds that carry an effect; 4 wrong-signed (0.2)")
pp <- rd(ro, "power_pattern.tsv"); pp4 <- a4(pp)
g <- function(tt, sc, pt) { x <- pp4[test %in% tt & scope == sc & pattern %in% pt]; if (nrow(x)) sum(x$n_reject) / sum(x$n_tests) else NA }
ok(near(g("total", "variant", "shared"), 1, 1e-12) && near(g("total", "variant", "focal"), 0.5, 1e-12), "pattern: power on total 1 for shared effects, 0.5 for focal (ancestry-specific) ones")
ok(near(g(c("anc1", "anc2", "anc3"), "background_effect", c("shared", "focal")), 70 / 80, 1e-12) && near(g(c("anc1", "anc2", "anc3"), "background_null", "focal"), 0, 1e-12) &&
   near(pp[abs(alpha - 0.01) < 1e-12 & scope == "background_null", sum(n_reject) / sum(n_tests)], 8 / 40, 1e-12), "pattern: per-background power 70 / 80 where the background carries the effect; 0 / 40 (8 / 40 at 0.01) where it does not")
cm <- a4(rd(ro, "claims.tsv")); cc_ <- cm[set == "causal"]; cn_ <- cm[set == "null"]
ok(nrow(cc_) == 1 && cc_$test == "joint" && cc_$n_parent == 40 && cc_$n_level1 == 30 && cc_$n_claims == 75 && cc_$n_false_claims == 5 && cc_$n_sign_wrong == 4 && near(cc_$false_claim_rate, 5 / 75, 1e-12),
   "claims: causal variants: 30 pass level 1, 75 background claims, 5 false (gated: v31-v33 do not count), 4 right-but-wrong-signed")
ok(nrow(cn_) == 1 && cn_$n_parent == 100 && cn_$n_level1 == 2 && cn_$n_claims == 2 && cn_$n_false_claims == 2, "claims: the two null variants that pass level 1 make 2 claims, both false")
sbr <- rd(ro, "scoreboard.tsv")[method_id == "eng.la.base"]
ok(nrow(sbr) == 1 && near(sbr$power, 0.75, 1e-12) && sbr$dir_test == "total" && near(sbr$dir_power, 0.675, 1e-12) && near(sbr$sign_error, 0.1, 1e-12) && near(sbr$power_shared, 1, 1e-12) && near(sbr$power_specific, 0.5, 1e-12) &&
   sbr$n_claims == 77 && near(sbr$level2_false_claim, 7 / 77, 1e-12), "scoreboard carries the read-outs at readout.alpha: power, directional power, sign error, shared / specific power, level-2 false-claim rate 7 / 77")
ef1 <- rd(ro, "effect.tsv")[test == "anc1"]; et1 <- rd(ro, "effect_truth.tsv")
ok(near(ef1$truth_mean, 0.4, 1e-12) && near(ef1$bias, 0, 1e-12) && et1$truth_column == "beta_marginal" && et1$n_fallback_beta == 0 && rd(ro, "summary_info.tsv")[key == "effect_truth", value] == "beta_marginal",
   "effect: with beta_marginal in truth.tsv the estimates (0.4) are scored against it (bias 0), and the summary says beta_marginal was used")
ro2 <- file.path(tmp, "readouts_cond"); dir.create(ro2); invisible(rp_make_synth_readouts(ro2, marginal = FALSE)); r <- rs("summarise.R", "--run_dir", shQuote(ro2))
ef2 <- rd(ro2, "effect.tsv")[test == "anc1"]
ok(r$status == 0 && near(ef2$truth_mean, 0.5, 1e-12) && near(ef2$bias, -0.1, 1e-12) && rd(ro2, "effect_truth.tsv")$truth_column == "beta" && near(a4(rd(ro2, "direction.tsv"))[test == "total", dir_power], 0.675, 1e-12),
   "effect: without beta_marginal the planted beta is the truth (bias -0.1) and the table says beta; signs and claims do not depend on it")
tr3 <- fread(file.path(ro2, "data", "c00001", "b001", "truth.tsv")); tr3[, beta_marginal := ifelse(k == 1, NA_real_, 0.8 * beta)]; ss_fwrite(tr3, file.path(ro2, "data", "c00001", "b001", "truth.tsv"))
r <- rs("summarise.R", "--run_dir", shQuote(ro2), "--force"); et3 <- rd(ro2, "effect_truth.tsv")
ok(r$status == 0 && grepl("beta where missing", et3$truth_column) && et3$n_fallback_beta == 40 && near(rd(ro2, "effect.tsv")[test == "anc1", truth_mean], 0.5, 1e-12), "effect: a truth row without beta_marginal falls back to beta, and the count of such rows is recorded")
r <- rs("report.R", "--run_dir", shQuote(ro), "--no_html"); md <- if (file.exists(file.path(ro, "report", "REPORT.md"))) paste(readLines(file.path(ro, "report", "REPORT.md")), collapse = "\n") else ""
ok(r$status == 0 && grepl("Sign-error rate and directional power", md) && grepl("Shared vs specific power", md) && grepl("Level-2 false-claim rate", md) && grepl("\\*\\*beta_marginal\\*\\*", md), "REPORT.md has the three read-out tables and names the truth column of the effect estimates")
pr_ <- rd(run, "direction.tsv"); ok(!is.null(pr_) && nrow(pr_) > 0 && all(c("power_pattern.tsv", "claims.tsv", "effect_truth.tsv") %in% list.files(file.path(run, "summary"))), "the standard synthetic study writes the read-out tables too")

if (!keep) unlink(tmp, recursive = TRUE)
cat(sprintf("%d passed, %d failed\n", npass, nfail)); quit(status = if (nfail) 1L else 0L)
