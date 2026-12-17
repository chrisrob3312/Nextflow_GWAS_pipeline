#!/usr/bin/env Rscript
# ============================================================================
# simstudy/report/report.R: the write-up of a run, <run>/report/REPORT.md (and REPORT.html when pandoc is on PATH)
# ============================================================================
#   Rscript simstudy/report/report.R --run_dir <run> [--no_html] [--max_rows 40]
# Reads <run>/summary/ (summarise.R), <run>/plots/plots.tsv and <run>/plots/data/ (plots.R), grid.tsv, config.tsv and
# record/run.tsv when they exist. Sections: the run; the design, read back from the grid; what ran, failed, was not
# applicable or not installed; the pass rules as fixed before the results; the verdict of every rule; every figure with
# a two-line reading; controls; rule cutoffs; effect estimates; runtime and memory; what is not shown.
# EVERY number in the text is computed here from those tables; none is typed. A table that is empty is said to be empty.
# Exit 1 when there are no summaries at all (run summarise.R first); missing plots are reported in the text, not an error.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..")); source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "report_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--run_dir", type = "character", help = "the run directory (with summary/, and plots/ when plots.R has run)"),
    make_option("--no_html", action = "store_true", default = FALSE, help = "do not call pandoc"),
    make_option("--max_rows", type = "integer", default = 40L, help = "longest table printed in full; longer ones show their first rows and name the file [40]")),
    "The Markdown write-up of a simulation-study run; every number is read from the summary tables.", required = "run_dir")
run <- opt$run_dir; sdir <- file.path(run, "summary"); pdir <- file.path(run, "plots"); odir <- file.path(run, "report")
if (!file.exists(file.path(sdir, "summary_info.tsv"))) ss_stop("no summaries in ", sdir, ": run summarise.R --run_dir ", run, " first")
dir.create(odir, showWarnings = FALSE)
rd <- function(nm, dir = sdir) { f <- file.path(dir, nm); if (!file.exists(f)) return(NULL)
    data.table::fread(f, sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = list(character = c("cell_id", "method_id", "trait", "mode", "analysis", "test", "stratum", "block", "state", "verdict", "feature", "check_id", "cells")[0])) }
chr <- function(d, cols) { if (!is.null(d)) for (cc in intersect(cols, names(d))) data.table::set(d, j = cc, value = as.character(d[[cc]])); d }
IDC <- c("cell_id", "method_id", "trait", "mode", "analysis", "test", "stratum", "block")
info <- ss_read_kv(file.path(sdir, "summary_info.tsv")); R <- rp_read_rules(file.path(sdir, "pass_rules.used.tsv"))
grid <- rp_grid(run); gf <- ss_grid_factors()
cells <- chr(rd("cells.tsv"), IDC); status <- chr(rd("status.tsv"), IDC); verdict <- chr(rd("verdict.tsv"), IDC); sb <- chr(rd("scoreboard.tsv"), IDC); choice <- rd("choice.tsv")
red <- chr(rd("reduction.tsv"), IDC); flt <- chr(rd("fault.tsv"), IDC); cutc <- chr(rd("cutoff_check.tsv"), IDC); eff <- chr(rd("effect.tsv"), IDC); rt <- chr(rd("runtime.tsv"), IDC)
mem <- rd("memory.tsv"); notes <- rd("notes.tsv"); cal <- chr(rd("calibration.tsv"), IDC); pooled <- chr(rd("pooled_type1.tsv"), IDC)
man <- if (file.exists(file.path(pdir, "plots.tsv"))) data.table::fread(file.path(pdir, "plots.tsv"), sep = "\t", quote = "", colClasses = list(character = c("file", "kind", "trait", "mode", "factor", "cell_id", "note"))) else NULL
runrec <- if (file.exists(file.path(run, "record", "run.tsv"))) ss_read_kv(file.path(run, "record", "run.tsv")) else list()
config <- if (file.exists(file.path(run, "config.tsv"))) ss_read_kv(file.path(run, "config.tsv")) else list()

# ---- small helpers: all formatting of numbers goes through these ---------------------------------------------------------------
out <- character(0); P <- function(...) out <<- c(out, paste0(...)); B <- function() out <<- c(out, "")
num <- function(x, d = 2) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))
pct <- function(x, d = 0) ifelse(is.na(x), "-", paste0(formatC(100 * x, format = "f", digits = d), " %"))
big <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
lev <- function(a) vapply(a, function(z) if (is.na(z)) "-" else format(z, scientific = z < 1e-3, digits = 2), "")
ci <- function(lo, hi, d = 2) paste0("[", num(lo, d), ", ", num(hi, d), "]")
n0 <- function(d) if (is.null(d)) 0L else nrow(d)
md_table <- function(d, file = NULL, max_rows = opt$max_rows) {
    if (!n0(d)) { P("*(no rows)*"); B(); return(invisible()) }
    more <- nrow(d) > max_rows; x <- as.data.frame(if (more) d[seq_len(max_rows)] else d, stringsAsFactors = FALSE, check.names = FALSE)
    for (j in seq_along(x)) x[[j]] <- if (is.numeric(x[[j]]) && !is.integer(x[[j]])) ifelse(is.na(x[[j]]), "-", ifelse(abs(x[[j]]) < 1e-3 & x[[j]] != 0, formatC(x[[j]], format = "g", digits = 2), formatC(x[[j]], format = "fg", digits = 3))) else ifelse(is.na(x[[j]]), "-", gsub("|", "/", as.character(x[[j]]), fixed = TRUE))
    P("| ", paste(names(x), collapse = " | "), " |"); P("|", paste(rep("---", ncol(x)), collapse = "|"), "|")
    for (i in seq_len(nrow(x))) P("| ", paste(unlist(x[i, ]), collapse = " | "), " |")
    if (more) { B(); P("*First ", max_rows, " of ", big(nrow(d)), " rows", if (!is.null(file)) paste0("; all of them are in `", file, "`") else "", ".*") }
    B()
}
names_list <- function(x, n = 6) { x <- unique(x); if (!length(x)) "none" else if (length(x) > n) paste0(paste(x[seq_len(n)], collapse = ", "), " and ", length(x) - n, " more") else paste(x, collapse = ", ") }

# ---- 0. title -----------------------------------------------------------------------------------------------------------------------------
P("# Simulation study: write-up of run `", runrec$run_id %||% basename(normalizePath(run)), "`"); B()
P("- Written ", format(Sys.time(), "%F %H:%M"), " from the tables in `summary/` (made ", info$written, "). Every number below is read from those tables.")
P("- Preset: ", config$preset %||% runrec$preset %||% "not recorded", ". Code: ", runrec$code_commit %||% "commit not recorded", if (identical(runrec$code_dirty, "yes") || identical(runrec$code_dirty, "1")) " (the tree had uncommitted changes)" else "", ".")
P("- All data are simulated. MRD is a quantitative trait here, not a trait type of its own.")
B()

# ---- 1. in short ----------------------------------------------------------------------------------------------------------------------------
P("## 1. In short"); B()
n_cells <- n0(cells); done <- if (n_cells) sum(cells$blocks_analysed > 0) else 0L
full <- if (n_cells) sum(!is.na(cells$blocks_planned) & cells$blocks_analysed >= cells$blocks_planned) else 0L
P("- Cells: ", done, " of ", n_cells, " have results", if (n_cells && any(!is.na(cells$blocks_planned))) paste0("; ", full, " have every planned block") else "", ".")
if (n0(status)) { ms <- status[!rp_is_sweep(method_id), .(ok = sum(n_calls[status == "ok"]), all = sum(n_calls)), by = method_id]
    P("- Methods: ", sum(ms$ok > 0), " of ", nrow(ms), " called methods returned results; ", sum(ms$ok == 0), " returned none (", names_list(ms$method_id[ms$ok == 0]), ").") } else P("- Methods: no method call is recorded.")
if (n0(verdict)) { vv <- verdict[, .(pass = sum(verdict == "pass" | verdict == "fault_detected"), fail = sum(grepl("^fail", verdict) | verdict == "fault_not_detected"), open = sum(!(verdict %in% c("pass", "fault_detected", "fault_not_detected") | grepl("^fail", verdict)))), by = rule][order(rule)]
    for (i in seq_len(nrow(vv))) P("- ", vv$rule[i], ": ", vv$pass[i], " as required, ", vv$fail[i], " not, ", vv$open[i], " could not be judged.")
    if (any(verdict$provisional %in% 1L)) P("- ", sum(verdict$provisional %in% 1L), " verdict(s) are PROVISIONAL: the run has too few null tests for ", lev(R$type1.alpha_main), ", so they were read at a larger level (column `alpha`).")
} else P("- No verdict could be formed: there are no result rows with status ok.")
if (n0(choice)) { cd <- choice[candidate == 1L]
    P("- Engine versions that fail none of the rules they were judged on: ", if (nrow(cd)) paste(sprintf("%s (mean power %s)", cd$feature, pct(cd$mean_power)), collapse = ", ") else "none", ". The rules do not choose a version; the owner decides (section 5).") }
B()

# ---- 2. design ----------------------------------------------------------------------------------------------------------------------------------
P("## 2. Design, read back from the grid"); B()
if (is.null(grid)) { P("The run has no readable `grid.tsv`. Cells are listed by id only; nothing below is drawn or pooled by factor."); B() } else {
    dz <- grid[, .N, by = design]
    P("- ", nrow(grid), " cells: ", paste(sprintf("%d %s", dz$N, dz$design), collapse = ", "), ".")
    cen <- grid[design == "centre"]
    if (nrow(cen)) { key <- c("n", "k_anc", "frac_admixed", "minority_share", "fam_share", "fst", "af_gap_local", "maf", "prevalence", "event_rate", "h2_bg", "m_null", "n_causal", "n_blocks", "reps_per_block")
        P("- Centre cell: ", paste(sprintf("%s = %s", key, vapply(key, function(k) as.character(cen[[k]][1]), "")), collapse = ", "), ".")
        nn <- as.numeric(cen$m_null[1]) * as.numeric(cen$n_blocks[1]) * as.numeric(cen$reps_per_block[1])
        sm <- SS_ALPHAS[nn * SS_ALPHAS >= R$min_expected]
        P("- A full centre cell gives ", big(nn), " null tests per method and test, so a single cell resolves false-positive rates down to ", if (length(sm)) lev(min(sm)) else "none of the levels", " (at least ", R$min_expected, " expected rejections); smaller levels are read after pooling cells.") }
    st <- setdiff(unique(unlist(strsplit(grid$stepped[grid$design == "oat"], "+", fixed = TRUE))), "none")
    if (length(st)) { P("- Factors stepped one at a time (", length(st), "):"); B()
        md_table(data.table::rbindlist(lapply(st, function(f) data.table::data.table(factor = f, what = gf$what[gf$factor == f], `values in this run` = paste(sort(unique(c(grid[[f]][grid$design == "oat" & grid$stepped == f], grid[[f]][grid$design == "centre"]))), collapse = ", ")))), max_rows = 100) } else { P("- No factor is stepped one at a time in this grid."); B() }
    ot <- grid[design %in% c("interaction", "special"), .(cell_id, design, changed = stepped)]
    if (nrow(ot)) { P("Interaction and special cells:"); B(); md_table(ot, "grid.tsv") }
}

# ---- 3. what ran ------------------------------------------------------------------------------------------------------------------------------------
P("## 3. What ran, and what did not"); B()
if (!n_cells) { P("No cell has a summary."); B() } else {
    inc <- cells[is.na(blocks_planned) | blocks_analysed < blocks_planned]
    P("- Blocks analysed: ", big(sum(cells$blocks_analysed)), if (any(!is.na(cells$blocks_planned))) paste0(" of ", big(sum(cells$blocks_planned, na.rm = TRUE)), " planned") else "", "; phenotype replicates analysed: ", big(sum(cells$replicates_analysed)), ".")
    if (nrow(inc[!is.na(blocks_planned)])) { P("- Cells with fewer blocks than planned (", nrow(inc[!is.na(blocks_planned)]), "):"); B(); md_table(inc[!is.na(blocks_planned)], "summary/cells.tsv") } else B()
}
if (n0(status)) {
    s <- status[!rp_is_sweep(method_id)]; s[, kind := ifelse(status == "ok", "ok", ifelse(status %in% c("not_applicable", "not_installed"), status, "failed"))]
    w <- data.table::dcast(s[, .(n = sum(n_calls)), by = .(method_id, kind)], method_id ~ kind, value.var = "n", fill = 0L)
    for (k in c("ok", "not_applicable", "not_installed", "failed")) if (!k %in% names(w)) w[, (k) := 0L]
    P("Method calls by outcome (settings sweeps `<id>#<tag>` left out):"); B(); md_table(w[, .(method_id, ok, not_applicable, not_installed, failed)][order(-failed, -not_installed, method_id)], "summary/status.tsv", max_rows = 80)
    fl <- s[kind == "failed", .(calls = sum(n_calls), methods = names_list(method_id, 4)), by = .(reason = sub("^failed:", "", status))][order(-calls)]
    if (nrow(fl)) { P("Why calls failed:"); B(); md_table(fl, "summary/status.tsv", max_rows = 20) } else { P("No method call failed."); B() }
    ni <- unique(s[kind == "not_installed", method_id]); if (length(ni)) { P("Not installed on the machines that ran this (their results are absent, not zero): ", names_list(ni, 30), "."); B() }
} else { P("No calls table was found, so there is no record of which method ran."); B() }
if (n0(sb) && any(sb$state == "not_run")) { P("Registered but never called in this run: ", names_list(sb$method_id[sb$state == "not_run"], 60), "."); B() }
if (n0(notes)) { P("Files that could not be read (", nrow(notes), "):"); B(); md_table(notes, "summary/notes.tsv", max_rows = 20) }

# ---- 4. pass rules ---------------------------------------------------------------------------------------------------------------------------------------
P("## 4. The pass rules, fixed before the results"); B()
P("- Rules file: `", info$pass_rules_path, "` (md5 ", info$pass_rules_md5, ", last changed ", info$pass_rules_mtime, "). First result table: ", info$first_result_mtime, ". Rules older than the first result: **", info$pass_rules_before_results, "**.")
P("- Intervals of false-positive rates: ", if (R$type1.interval == "replicate") "exact binomial on the effective number of tests, after the design effect between phenotype replicates (variants of one replicate share one outcome)" else "plain exact binomial", ".")
B(); md_table(attr(R, "table")[, .(key, value, source, what)], max_rows = 100)

# ---- 5. verdicts -------------------------------------------------------------------------------------------------------------------------------------------
P("## 5. Verdicts"); B()
if (!n0(verdict)) { P("There is nothing to judge: no result row has status ok."); B() } else {
    P("Counts per rule and verdict (one row of `summary/verdict.tsv` per method x trait x mode x analysis x test x scope):"); B()
    md_table(verdict[, .(n = .N), by = .(rule, verdict)][order(rule, verdict)], max_rows = 100)
    bad <- verdict[grepl("^fail", verdict) | verdict == "fault_not_detected", .(rule, method_id, trait, mode, test, scope, verdict, alpha = lev(alpha), value = num(value), interval = ifelse(is.na(ci_lo), "-", ci(ci_lo, ci_hi)))]
    P("Rows that are not as required (", nrow(bad), "):"); B(); md_table(bad, "summary/verdict.tsv")
    P("Reading notes: in *R2 planted fault* the method is meant to fail, so `fault_detected` is the good outcome and `fault_not_detected` means the cell does not test what it should. ",
      "A 95 % interval is used for every single verdict, so among many calibrated method x scope pairs a few fail by chance."); B()
    P("### Rule 5: ranking of the engine versions (nothing is chosen here)"); B()
    if (n0(choice)) { md_table(choice, max_rows = 30)
        P("`candidate` = fails no rule it was judged on and is not the stacked negative control. `mean_power` = mean power at ", lev(R$choice.power_alpha), " of the headline test over the cells that are not the clean control (mega and local-ancestry analyses). ",
          "Versions within ", R$choice.power_tie, " of the best are tied; the simpler and faster one is preferred, and **the owner decides**."); B() } else { P("No engine version has verdicts yet."); B() }
}

# ---- 6. figures -----------------------------------------------------------------------------------------------------------------------------------------------
P("## 6. Figures"); B()
pdat <- function(file) { f <- file.path(pdir, "data", sub("\\.png$", ".tsv", file)); if (file.exists(f)) data.table::fread(f, sep = "\t", quote = "", na.strings = "NA") else NULL }
eng_ref <- function(series) { m <- grep("melded", series, value = TRUE); m <- m[!grepl("strata", m)]; if (length(m)) m[1] else { b <- grep("^Engine", series, value = TRUE); if (length(b)) b[1] else series[1] } }
reading <- function(kind, file, row) {
    d <- pdat(file); if (is.null(d) || !nrow(d)) return(c("The numbers behind this figure were not saved, so no reading is given.", ""))
    if (kind == "power_vs") { a <- d[grepl("nominal", panel)]; r <- eng_ref(unique(a$series)); e <- a[series == r]; cmp <- a[series != r & !grepl("negative control", series) & !series %in% a[inflated_here == 1, series], .(p = mean(power)), by = series][order(-p)]
        m <- d[grepl("matched", panel)]; mr <- if (nrow(m)) m[, .(p = mean(power)), by = series][order(-p)] else NULL
        return(c(sprintf("%s: power runs from %s (at %s = %s) to %s (at %s) across the steps. %s", r, pct(min(e$power)), row$factor, e$x[which.min(e$power)], pct(max(e$power)), e$x[which.max(e$power)],
                         if (nrow(cmp)) sprintf("The best other method that is not inflated is %s, mean power %s against %s.", cmp$series[1], pct(cmp$p[1]), pct(mean(e$power))) else "No other calibrated method is on this figure."),
                 sprintf("%d of %d points are faded (inflated in that cell: %s). %s", sum(a$inflated_here == 1), nrow(a), names_list(a$series[a$inflated_here == 1], 3),
                         if (!is.null(mr)) sprintf("At matched type I error the order is: %s.", paste(sprintf("%s %s", mr$series, pct(mr$p)), collapse = "; ")) else "Power at matched type I error could not be computed (too few null tests)."))) }
    if (kind == "type1_vs") { a <- d[alpha == min(alpha)]; hi <- a[lo > R$type1.inflated_lo_main]; lw <- a[hi < R$type1.conservative_hi_main]; r <- eng_ref(unique(a$series)); e <- a[series == r]
        return(c(sprintf("At %s, %d of %d points lie wholly above the band (%s) and %d wholly below (%s).", lev(min(d$alpha)), nrow(hi), nrow(a), names_list(hi$series, 4), nrow(lw), names_list(lw$series, 4)),
                 sprintf("%s: observed / expected between %s and %s across the steps of %s.", r, num(min(e$ratio)), num(max(e$ratio)), row$factor))) }
    if (kind == "qq") { d <- d[order(lambda_median)]
        return(c(sprintf("Median lambda runs from %s (%s) to %s (%s); %s null tests per method.", num(d$lambda_median[1]), d$series[1], num(d$lambda_median[nrow(d)]), d$series[nrow(d)], big(max(d$n_tests))),
                 sprintf("In the 1 %% tail the largest lambda is %s (%s). A line above the grey region has too many small p-values.", num(max(d$lambda_1pct)), d$series[which.max(d$lambda_1pct)]))) }
    if (kind == "feature_ladder") { f <- d[grepl("^False", panel)]; w <- f[grepl("WITH the", cells)]; wo <- f[grepl("WITHOUT", cells)]; pw <- d[grepl("^Power", panel)]
        g <- function(x, ft) { v <- x$y[x$feature == ft]; if (length(v)) num(v[1]) else "not run" }
        return(c(sprintf("With the situation present, observed / expected false positives are %s for base, %s for melded and %s for the stacked control; outside the band (interval wholly out): %s.", g(w, "base"), g(w, "melded"), g(w, "double"),
                         names_list(w$feature[w$lo > R$type1.inflated_lo_main | w$hi < R$type1.conservative_hi_main])),
                 sprintf("Without it, every version should sit on base (%s): melded %s; outside the band: %s. Power, with / without: base %s / %s, melded %s / %s.", g(wo, "base"), g(wo, "melded"),
                         names_list(wo$feature[wo$lo > R$type1.inflated_lo_main | wo$hi < R$type1.conservative_hi_main]), g(pw[grepl("WITH the", cells)], "base"), g(pw[grepl("WITHOUT", cells)], "base"), g(pw[grepl("WITH the", cells)], "melded"), g(pw[grepl("WITHOUT", cells)], "melded")))) }
    if (kind == "ladder") { f <- d[grepl("^False", panel)]; pw <- d[grepl("^Power", panel)]
        # the step read: where the lowest rung (base) has the most false positives, i.e. where the situation bites
        b0 <- f[order == min(order)]; top <- if (nrow(b0)) b0$x[which.max(b0$y)] else if (nrow(pw)) pw$x[1] else NA
        fl <- f[x == top][order(order)]; pl <- pw[x == top][order(order)]; out_b <- f[lo > R$type1.inflated_lo_main | hi < R$type1.conservative_hi_main]
        return(c(if (nrow(fl)) sprintf("Where the lowest rung has the most false positives (%s = %s), observed / expected (%s): %s. Points wholly outside the band: %s.", row$factor, fl$x[1], sub("^False positives: observed / expected ", "", unique(fl$panel)[1]), paste(sprintf("%s %s", fl$label, num(fl$y)), collapse = "; "),
                                       if (nrow(out_b)) names_list(paste0(out_b$label, " at ", out_b$x), 6) else "none") else "No false-positive rate is resolvable on this ladder.",
                 if (nrow(pl)) sprintf("Power at %s = %s (%s): %s. Labels from %s.", row$factor, pl$x[1], sub("^Power at ", "", unique(pl$panel)[1]), paste(sprintf("%s %s", pl$label, pct(pl$y)), collapse = "; "), unique(d$source)[1]) else "No power rows on this ladder.")) }
    if (kind == "rule_sweep") { f <- d[grepl("^False", panel)]; pw <- d[grepl("^Power", panel)]
        return(c(if (nrow(f)) sprintf("Observed / expected false positives move between %s and %s as the cutoff moves (%s). Cutoffs wholly outside the band: %s.", num(min(f$y)), num(max(f$y)), unique(f$panel)[1], names_list(paste(f$base, f$cutoff)[f$lo > R$type1.inflated_lo_main | f$hi < R$type1.conservative_hi_main], 4)) else "No false-positive rate is resolvable for the sweep.",
                 if (nrow(pw)) sprintf("Power moves between %s and %s across the cutoffs.", pct(min(pw$y)), pct(max(pw$y))) else "No power rows for the sweep.")) }
    if (kind == "meta_layer") { pw <- d[grepl("^Power", panel)]; f <- d[grepl("^False", panel)]; out_band <- f[lo > R$type1.inflated_lo_main | hi < R$type1.conservative_hi_main]
        best <- pw[, .SD[which.max(y)], by = x]; g <- function(s, xx) { v <- pw$y[pw$test == s & pw$x == xx]; if (length(v)) pct(v[1]) else "not run" }
        return(c(paste0("Highest power per effect pattern: ", paste(sprintf("%s: %s (%s)", best$x, best$series, pct(best$y)), collapse = "; "), ". Fixed effect / RE2 / mega / mega + heterogeneity / RE2 on mega: ",
                        paste(sprintf("%s: %s / %s / %s / %s / %s", unique(pw$x), vapply(unique(pw$x), function(xx) g("fe", xx), ""), vapply(unique(pw$x), function(xx) g("re2", xx), ""), vapply(unique(pw$x), function(xx) g("total", xx), ""), vapply(unique(pw$x), function(xx) g("mega_joint", xx), ""), vapply(unique(pw$x), function(xx) g("mega_re2", xx), "")), collapse = "; "), "."),
                 sprintf("False positives wholly outside the band: %s. Power is comparable only among the methods inside it.", if (nrow(out_band)) names_list(paste0(out_band$series, " at ", out_band$x), 6) else "none"))) }
    if (kind == "runtime") { d <- d[order(sec)]
        return(c(sprintf("Fastest: %s, %s s per 1,000 tests; slowest: %s, %s s.", d$method_id[1], num(d$sec[1], 3), d$method_id[nrow(d)], num(d$sec[nrow(d)], 3)),
                 sprintf("Median over the %d methods: %s s per 1,000 tests. Times are wall seconds of whole method calls, null model included.", nrow(d), num(stats::median(d$sec), 3)))) }
    c("", "")
}
KIND_TITLE <- c(scoreboard = "Scoreboard", power_vs_overview = "Power against each stepped factor: every trait and mode", type1_vs_overview = "False positives against each stepped factor: every trait and mode",
                power_vs = "Power against each stepped factor, per trait and mode (comparators on the same axes)", type1_vs = "False positives against each stepped factor, per trait and mode",
                qq = "QQ plots of the null variants", feature_ladder = "Feature ladder: one correction at a time, then melded, then stacked", ladder = "Correction ladder: every rung against the factor that creates its situation", rule_sweep = "Rule cutoff sweeps", meta_layer = "Meta-analysis layer", runtime = "Runtime")
if (is.null(man) || !any(man$drawn == 1L)) { P("No figure has been drawn", if (is.null(man)) " (`plots.R` has not run for this run directory)" else "", ". See section 12 for the reasons."); B() } else {
    fig <- 0L
    for (k in names(KIND_TITLE)) { m <- man[kind == k & drawn == 1L]; if (!nrow(m)) next
        P("### ", KIND_TITLE[[k]]); B()
        for (i in seq_len(nrow(m))) { fig <- fig + 1L
            P("**Figure ", fig, ".** `plots/", m$file[i], "` (also as PDF)"); B(); P("![", sub("\\.png$", "", m$file[i]), "](../plots/", m$file[i], ")"); B()
            if (k == "scoreboard") { s <- sb[state != "not_run", .N, by = state][order(-N)]
                P("- ", paste(sprintf("%d %s", s$N, s$state), collapse = ", "), " among ", sum(s$N), " method x trait x block entries (headline test of each method).")
                P("- A tile is FAIL only when its interval excludes the nominal rate and null tests x alpha at the level read is at least ", R$type1.fail_min_expected, "; ", sum(sb$state == "too_few_nulls"), " entr", if (sum(sb$state == "too_few_nulls") == 1) "y lies" else "ies lie", " outside nominal on fewer expected rejections and are marked `too_few_nulls`, not failed.")
                P("- Fails are expected in the planted-fault cells for methods without the feature the cell needs; section 7 says which fails were planted.") }
            else if (k %in% c("power_vs_overview", "type1_vs_overview")) { P("- One panel per trait and mode; the per-panel figures and their readings follow below."); P("- Same axes and colours as the single-panel figures.") }
            else { r <- tryCatch(reading(k, m$file[i], m[i]), error = function(e) c(paste0("No reading: ", conditionMessage(e)), "")); P("- ", r[1]); if (nzchar(r[2])) P("- ", r[2]) }
            B() } }
}

# ---- 7. controls ------------------------------------------------------------------------------------------------------------------------------------------------
P("## 7. Clean controls and planted faults"); B()
P("**Clean control**: where a feature has nothing to correct it must change nothing. Read on the null variants as the share of tests whose -log10 p differs from the base version by at most ", R$control.median_abs_dlog10p,
  " (at least half, i.e. the median difference is below it), the false-positive band, and power within ", R$control.power_diff, " of base at ", lev(R$control.power_alpha), "."); B()
if (n0(red)) md_table(red[, .(check = check_id, method_id, trait, test, cells, `share unchanged` = num(share_small_diff, 3), `largest change` = num(max_abs_diff), `type I` = type1, `power - base` = ifelse(is.na(power_diff), "not read", num(power_diff, 3)), verdict)], "summary/reduction.tsv") else { P("*(no clean-control check could be formed)*"); B() }
P("**Planted fault**: where the situation is present, the uncorrected or naive method must fail pass rule 1. If it does not, the cell does not test anything."); B()
if (n0(flt)) md_table(flt[, .(check = check_id, method_id, trait, test, cells, alpha = lev(alpha), `obs / exp` = num(ratio), interval = ifelse(is.na(ci_lo), "-", ci(ci_lo, ci_hi)), verdict)], "summary/fault.tsv") else { P("*(no planted-fault check could be formed)*"); B() }
if (n0(red) || n0(flt)) { nc <- c(if (n0(red)) red$check_id[red$verdict %in% c("no_cell", "no_grid", "not_run")], if (n0(flt)) flt$check_id[flt$verdict %in% c("no_cell", "no_grid", "not_run")])
    if (length(nc)) { P("Checks that could not be read (no matching cell in the grid, or the method did not run there): ", names_list(nc, 30), "."); B() } }

# ---- 8. rule cutoffs --------------------------------------------------------------------------------------------------------------------------------------------------
P("## 8. Automatic rules and their cutoffs"); B()
P("For each rule, null tests just below and just above the cutoff are compared: observed over expected must agree (ratio of the two between ", R$cutoff.step_lo, " and ", R$cutoff.step_hi, ", or overlapping intervals), and just past the cutoff the corrected and uncorrected p must nearly agree."); B()
if (n0(cutc)) md_table(cutc[, .(method_id, trait, test, rule, cutoff, `below obs/exp` = paste(num(ratio_below), ci(lo_below, hi_below)), `above obs/exp` = paste(num(ratio_above), ci(lo_above, hi_above)), step = num(step), `both forms agree` = ifelse(is.na(both_forms_share), "-", pct(both_forms_share)), verdict)], "summary/cutoff_check.tsv") else { P("*(no method reported a rule column, so no cutoff could be checked)*"); B() }
rl <- chr(rd("rules.tsv"), IDC)
if (n0(rl)) { fr <- rl[alpha == max(alpha) & band %in% c("fired", "not_fired") & !rp_is_sweep(method_id), .(n = sum(n_tests)), by = .(method_id, trait, rule, band)]
    fr <- data.table::dcast(fr, method_id + trait + rule ~ band, value.var = "n", fill = 0); for (k in c("fired", "not_fired")) if (!k %in% names(fr)) fr[, (k) := 0]
    P("How often each rule fired on null variants (all cells):"); B(); md_table(fr[, .(method_id, trait, rule, `null tests` = big(fired + not_fired), `fired` = pct(fired / (fired + not_fired), 1))], "summary/rules.tsv") }

# ---- 9. effect estimates ---------------------------------------------------------------------------------------------------------------------------------------------------
P("## 9. Effect estimates (causal variants)"); B()
if (n0(eff)) { e <- eff[!rp_is_sweep(method_id), .(estimates = sum(n_est), `relative bias` = sum(bias * n_est) / sum(truth_mean * n_est), `mean SE / empirical SD` = sum(se_ratio * n_est, na.rm = TRUE) / sum(n_est[!is.na(se_ratio)]), `coverage 95 %` = sum(coverage95 * n_est) / sum(n_est)), by = .(method_id, trait, test)][order(method_id, trait, test)]
    P("Pooled over cells and strata. `anc<k>` rows are the per-background estimates. Coverage must lie in ", R$effect.coverage_lo, "-", R$effect.coverage_hi, " (rule 4). MRD has no single true effect on its scale and is left out."); B()
    P("Truth the estimates are scored against: **", info$effect_truth %||% "not recorded", "** (`summary/effect_truth.tsv`, per block). `beta_marginal` is the marginal effect a single-variant model estimates; for binary and time-to-event traits the planted `beta` is conditional on all causal variants and the polygenic score, so it is larger (non-collapsible) and bias against it is expected, not a fault."); B()
    md_table(e, "summary/effect.tsv")
} else { P("No method returned an effect estimate with a standard error for a causal variant with a known true effect."); B() }

# ---- 10. signs, effect patterns, per-background claims --------------------------------------------------------------------------------------
P("## 10. Signs, effect patterns and per-background claims"); B()
dirt <- chr(rd("direction.tsv"), IDC); patt <- chr(rd("power_pattern.tsv"), IDC); clmt <- chr(rd("claims.tsv"), IDC); ra <- R$readout.alpha
P("Read at ", lev(ra), " (`readout.alpha`; every level is in the tables). Sign and \"which background carries the effect\" are always judged against the planted `beta`."); B()
if (n0(dirt)) { x <- dirt[!rp_is_sweep(method_id) & abs(alpha - ra) < 1e-12 * ra, .(tests = sum(n_tests), rejected = sum(n_reject), `right sign` = sum(n_right_sign), `wrong sign` = sum(n_wrong_sign)), by = .(method_id, trait, mode, test)]
    x[, `:=`(`directional power` = ifelse(tests > 0, `right sign` / tests, NA_real_), `sign-error rate` = ifelse(rejected > 0, `wrong sign` / rejected, NA_real_))]
    P("**Sign-error rate and directional power** (Cao 2024): a rejection at a causal variant counts towards directional power only with the right sign; the sign-error rate is wrong-signed rejections over all rejections."); B()
    md_table(x[order(method_id, trait, test)], "summary/direction.tsv") } else { P("*(no causal test with an estimate and a nonzero planted effect)*"); B() }
if (n0(patt)) { x <- patt[!rp_is_sweep(method_id) & abs(alpha - ra) < 1e-12 * ra, .(tests = sum(n_tests), power = if (sum(n_tests) > 0) sum(n_reject) / sum(n_tests) else NA_real_), by = .(method_id, trait, mode, test, scope, pattern)]
    w <- data.table::dcast(x, method_id + trait + mode + test + scope ~ pattern, value.var = "power")
    P("**Shared vs specific power** (Gablenz 2026): power by planted effect pattern. `focal` is an effect on one background only (ancestry-specific). Scope `variant` = the variant-level tests; for `anc<k>`, `background_effect` = backgrounds that carry the effect, `background_null` = backgrounds that do not (a rejection there is a false per-background call, before any gating)."); B()
    md_table(w[order(method_id, trait, test, scope)], "summary/power_pattern.tsv") } else { P("*(no causal variant with a planted pattern was tested)*"); B() }
if (n0(clmt)) { x <- clmt[!rp_is_sweep(method_id) & abs(alpha - ra) < 1e-12 * ra, .(`level-1 variants` = sum(n_level1), claims = sum(n_claims), `false claims` = sum(n_false_claims), `right claims, wrong sign` = sum(n_sign_wrong)), by = .(method_id, trait, `level-1 test` = test, set)]
    x[, `false-claim rate` := ifelse(claims > 0, `false claims` / claims, NA_real_)]
    P("**Level-2 false-claim rate** (Yekutieli 2008): level 1 = the variant passes its joint (or Cauchy) test at ", lev(ra), "; level 2 = background k is claimed when its `anc<k>` p is at most ", R$claims.level2_alpha, " / K. ",
      "A claim is false when background k carries no planted effect, and every claim at a null variant is false. The child p-values are not independent of the parent here, so no bound is implied: this is measured."); B()
    md_table(x[order(method_id, trait, set)], "summary/claims.tsv") } else { P("*(no local-ancestry analysis with per-background tests, so no hierarchical claim)*"); B() }

# ---- 11. runtime and memory -----------------------------------------------------------------------------------------------------------------------------------------------------
P("## 11. Runtime and memory"); B()
if (n0(rt) && any(rt$n_ok > 0)) { r <- rt[n_ok > 0 & !rp_is_sweep(method_id), .(`calls ok` = sum(n_ok), `hours in total` = sum(sec_total) / 3600, `median s per call` = stats::median(sec_median, na.rm = TRUE), `s per 1,000 tests` = stats::median(sec_per_1k_tests, na.rm = TRUE)), by = .(method_id, trait)][order(-`hours in total`)]
    P("Total recorded method time: ", num(sum(rt$sec_total) / 3600, 2), " core-hours over ", big(sum(rt$n_calls)), " calls."); B(); md_table(r, "summary/runtime.tsv") } else { P("No completed call with a runtime."); B() }
if (n0(mem)) { P("Peak memory as recorded in the task records:"); B(); md_table(mem) } else { P("Peak memory: **not recorded**. The task records under `record/tasks/` carry no memory figure, so memory per method cannot be reported for this run."); B() }

# ---- 12. what is not shown --------------------------------------------------------------------------------------------------------------------------------------------------------
P("## 12. What is not shown"); B()
if (!is.null(man) && any(man$drawn == 0L)) { nd <- man[drawn == 0L, .(figures = .N, examples = names_list(sub("\\.png$", "", file), 3)), by = .(kind, reason = note)]
    P("- Figures not drawn (", sum(man$drawn == 0L), "):"); B(); md_table(nd, "plots/plots.tsv") } else if (is.null(man)) P("- No figure: `plots.R` has not been run.")
if (n0(cal)) { mx <- max(cal$n_tests); un <- SS_ALPHAS[mx * SS_ALPHAS < R$min_expected]
    if (length(un)) P("- False-positive rates at ", paste(lev(sort(un)), collapse = ", "), " are not resolvable in any single cell (the largest has ", big(mx), " null tests per method and test); `type1.tsv` carries those rows with `resolvable = 0`.")
    if (n0(pooled)) { pm <- max(pooled$n_tests, na.rm = TRUE); un2 <- SS_ALPHAS[pm * SS_ALPHAS < R$min_expected]; if (length(un2)) P("- Even pooled over cells, ", paste(lev(sort(un2)), collapse = ", "), " cannot be read (largest pool: ", big(pm), " tests). Power at those levels is nominal power and assumes calibration that this run cannot check there.") } }
P("- Power of the per-stratum analyses is in `power.tsv` but not drawn: a stratum's power is not comparable with a pooled analysis; the strata appear through their meta-analysis.")
P("- The curves show engine base, melded, the stacked control, today's engine and the comparators. The single-feature versions are in the feature ladder and in the tables only.")
P("- Per-background tests (`anc<k>`), `shared`, `total` and `het` of the local-ancestry mode are in the tables; the mode B curves draw the joint test (the Cauchy combination for the version that has it).")
P("- Lambda, QQ plots and matched critical values come from histograms of -log10 p in bins of ", info$bin_width_log10p, ", linear inside a bin: accurate to well under 1 % of lambda, not exact.")
P("- The true effect of `total`, `shared` and `fe` is the mean over backgrounds weighted by the EXPECTED alternate-allele count on each background (frequency x summed ancestry), not the realised count.")
P("- Rule 4 is applied to every estimate with a standard error, not only to refit estimates: the result table does not say which estimate came from a refit other than through `rule_refit`.")
P("- Not simulated at all, so not shown: phase switch errors, delayed entry, the X chromosome, and per-variant identity by descent between relatives.")
if (!n0(mem)) P("- Memory per method (see section 11).")
B()

md <- file.path(odir, "REPORT.md"); ss_atomic(md, function(tmp) writeLines(out, tmp))
ss_log("report: ", md, " (", length(out), " lines)")
if (!opt$no_html) {
    pd <- Sys.which("pandoc")[[1]]
    if (!nzchar(pd)) ss_log("report: pandoc is not on PATH, so REPORT.html was NOT made (the Markdown is complete)", level = "WARN") else {
        html <- file.path(odir, "REPORT.html"); old <- setwd(odir); on.exit(setwd(old))
        css <- "body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;line-height:1.45;color:#191919}table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border:1px solid #d0d0d0;padding:4px 8px;text-align:left}th{background:#f3f3f3}img{max-width:100%}code{background:#f3f3f3;padding:1px 4px}"
        hdr <- tempfile(fileext = ".html"); writeLines(paste0("<style>", css, "</style>"), hdr)
        run_pd <- function(flag) suppressWarnings(system2(pd, c("REPORT.md", "-f", "gfm", "-o", "REPORT.html", "--standalone", flag, "--metadata", shQuote("title=Simulation study report"), "-H", hdr), stdout = FALSE, stderr = FALSE))
        rc <- run_pd("--embed-resources"); if (!identical(rc, 0L)) rc <- run_pd("--self-contained")
        if (identical(rc, 0L) && file.exists("REPORT.html")) ss_log("report: ", html) else ss_log("report: pandoc failed (exit ", rc, "), REPORT.html was NOT made", level = "WARN")
    }
}
