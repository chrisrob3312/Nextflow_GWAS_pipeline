#!/usr/bin/env Rscript
# ============================================================================
# summarise_tte_grid.R: tables, figures and a one-screen digest of the time-to-event simulation grid
# ============================================================================
#   Rscript tests/sim/summarise_tte_grid.R --out <run dir>
# Reads <run dir>/cells.tsv (the manifest slurm/submit_tte_sims.sh wrote) and every cell output
# <run dir>/cells/<family>/<family>_<cell>.rds that tests/sim/sim_tte_grid.R wrote. A cell whose output is
# missing (its task failed, timed out or has not run) or cannot be read (a damaged file) is LISTED, on screen, in
# tables/missing_cells.tsv (column status) and in SUMMARY.md, and the rest is summarised without it.
# Writes, under <run dir>:
#   tables/bias_coverage.tsv  null_calibration.tsv  ph_check.tsv  tractor_vs_stratified.tsv (+ _bias)
#          power_survival.tsv  power_mrd.tsv  timings.tsv  missing_cells.tsv
#   figures/*.png and *.pdf    SUMMARY.md    sendback_tte.tgz (tables + figures + SUMMARY.md; no raw data)
# Power = the share of replicates with p below the threshold; a test that did not run (e.g. the background's
# minor allele count below the pipeline's gate of 10) counts as NOT significant, as it would in a real GWAS.
# ============================================================================
suppressPackageStartupMessages({ library(ggplot2) })
argv <- commandArgs(TRUE)
OUT <- { i <- which(argv == "--out"); if (length(i) == 0 || i == length(argv)) stop("usage: summarise_tte_grid.R --out <run dir>"); argv[i + 1] }
if (!file.exists(file.path(OUT, "cells.tsv"))) stop(file.path(OUT, "cells.tsv"), " is missing: the manifest slurm/submit_tte_sims.sh writes")
if (isTRUE(capabilities("cairo"))) options(bitmapType = "cairo")       # PNGs on a node without X11
TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
dir.create(TAB, showWarnings = FALSE, recursive = TRUE); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

PAL <- c(navy = "#0E2841", teal = "#156082", orange = "#E97132", forest = "#196B24", plum = "#A02B93", cyan = "#0F9ED5")
ALPHAS <- c(5e-8, 1e-6, 1e-4)
SCREENS <- c(1e-4, 1e-5, 5e-6)
MAF_LABEL <- c(S1 = "focal .20 / EUR .05", S2 = "focal .10 / EUR .01", S3 = "equal .10 / .10", S4 = "focal .05 / EUR .20")
focal_of <- function(model) ifelse(model %in% c("LAT3", "MIXED"), "AMR", "AFR")

# ---------------------------------------------------------------------------
# Read the manifest and the cells; list what is missing
# ---------------------------------------------------------------------------
man <- read.delim(file.path(OUT, "cells.tsv"), stringsAsFactors = FALSE)
man$file <- file.path(OUT, "cells", man$family, sprintf("%s_%04d.rds", man$family, man$cell_id))
# Read every cell's output. A file that exists but cannot be read (cut short, e.g. a task killed while writing by an
# older version that wrote in place) does not stop the summary: it is listed with the missing cells, with R's message.
man$status <- ifelse(file.exists(man$file), "ok", "missing")
cells <- vector("list", nrow(man))
for (i in which(man$status == "ok")) {
    cells[i] <- list(tryCatch(readRDS(man$file[i]), error = function(e) { man$status[i] <<- paste("unreadable:", conditionMessage(e)); NULL }))
}
man$present <- man$status == "ok"
cells <- cells[man$present]
missing <- man[!man$present, c("status", setdiff(names(man), c("file", "present", "status")))]
write.table(missing, file.path(TAB, "missing_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
n_unread <- sum(grepl("^unreadable", missing$status)); n_absent <- sum(missing$status == "missing")
cat(sprintf("cells in the manifest: %d; with output: %d; missing: %d; unreadable: %d\n", nrow(man), sum(man$present), n_absent, n_unread))
if (n_absent) {
    cat("MISSING cells (family, cell_id):\n")
    ms <- missing[missing$status == "missing", ]
    for (f in unique(ms$family)) cat(sprintf("  %s: %s\n", f, paste(ms$cell_id[ms$family == f], collapse = ", ")))
}
if (n_unread) {
    cat("UNREADABLE cell files (left out of every table; move the file aside, then --resume reruns the cell):\n")
    un <- man[grepl("^unreadable", man$status), ]
    for (i in seq_len(nrow(un))) cat(sprintf("  %s: %d  %s  (%s)\n", un$family[i], un$cell_id[i], un$file[i], un$status[i]))
}
fam_of <- vapply(cells, `[[`, "", "family")
by_fam <- function(f) cells[fam_of == f]

`%||%` <- function(a, b) if (is.null(a)) b else a
# timings: measured seconds per cell, against the grid's estimate
tim <- do.call(rbind, lapply(cells, function(r) data.frame(family = r$family, cell_id = r$cell$cell_id, reps = r$cell$reps, n = r$cell$n,
                                                           secs = round(r$secs_cell %||% r$secs, 1), est_sec = r$cell$est_sec)))
if (!is.null(tim)) write.table(tim, file.path(TAB, "timings.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

writet <- function(df, name) { write.table(df, file.path(TAB, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); cat("wrote tables/", name, " (", nrow(df), " rows)\n", sep = "") }
save_fig <- function(p, name, w = 9, h = 6) {
    ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
    ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
    cat("wrote figures/", name, ".png and .pdf\n", sep = "")
}
theme_tte <- theme_bw(base_size = 10) + theme(legend.position = "bottom", strip.background = element_rect(fill = "grey95"))
pw <- function(p, a) mean(!is.na(p) & p < a)                 # power: a test that did not run is not a hit
md_table <- function(df) {
    if (is.null(df) || nrow(df) == 0) return("(no rows)\n")
    df[] <- lapply(df, function(x) if (is.numeric(x)) ifelse(is.na(x), "-", format(signif(x, 3), trim = TRUE)) else as.character(x))
    paste0("| ", paste(names(df), collapse = " | "), " |\n|", paste(rep("---", ncol(df)), collapse = "|"), "|\n",
           paste0("| ", apply(df, 1, paste, collapse = " | "), " |", collapse = "\n"), "\n")
}
summary_md <- c()
add <- function(...) summary_md <<- c(summary_md, paste0(...))
# the exact coxph refit, per background a: was a's dose term in the fit (its MAC passed the gate and the fit ran), and
# is a's own estimate finite (|BETA| < 10, SE < 5)? Judged per background: another term's divergence does not matter.
exact_tested <- function(d, a) d$exact_ok %in% 1 & d[[paste0("inx_", a)]] %in% 1
exact_keep <- function(d, a) {
    b <- d[[paste0("bx_", a)]]; s <- d[[paste0("sex_", a)]]
    exact_tested(d, a) & is.finite(b) & is.finite(s) & abs(b) < 10 & s < 5
}

# ---------------------------------------------------------------------------
# A. Bias and coverage: one-step (pipeline) vs exact coxph, per background
# ---------------------------------------------------------------------------
cellA <- by_fam("A")
bias <- NULL
if (length(cellA)) {
    bias <- do.call(rbind, lapply(cellA, function(r) {
        d <- r$reps; cl <- r$cell; anc <- sub("^true_", "", grep("^true_", names(d), value = TRUE))
        do.call(rbind, lapply(anc, function(a) {
            truth <- d[[paste0("true_", a)]][1]
            est <- function(b, s, keep) {
                b <- b[keep]; s <- s[keep]; ok <- !is.na(b) & !is.na(s)
                b <- b[ok]; s <- s[ok]
                data.frame(n_used = length(b), mean_est = mean(b), median_est = median(b), emp_sd = sd(b), mean_se = mean(s),
                           coverage = mean(b - 1.96 * s <= truth & truth <= b + 1.96 * s))
            }
            # The exact coxph estimate of THIS background is kept whatever the other terms did (exact_keep): one sparse
            # background whose ML estimate runs off to infinity makes coxph warn, but the other backgrounds' estimates in
            # that fit are still finite and valid. Its own estimate is "infinite" (the ML estimate does not exist: no
            # event, or no non-event, among its carriers) when |BETA| >= 10 or SE >= 5.
            tested <- exact_tested(d, a); keep <- exact_keep(d, a); inf <- tested & !keep
            firth <- !is.null(d[[paste0("bf_", a)]])
            fk <- if (firth) tested & d$firth_conv %in% 1 & is.finite(d[[paste0("bf_", a)]]) & is.finite(d[[paste0("sef_", a)]]) else FALSE
            rbind(cbind(estimator = "one-step (V^-1 U, model SE)", est(d[[paste0("b1_", a)]], d[[paste0("se1_", a)]], TRUE)),
                  cbind(estimator = "one-step (p-consistent SE_P)", est(d[[paste0("b1_", a)]], d[[paste0("sep_", a)]], TRUE)),
                  cbind(estimator = "exact coxph", est(d[[paste0("bx_", a)]], d[[paste0("sex_", a)]], keep)),
                  if (firth) cbind(estimator = "Firth coxph", est(d[[paste0("bf_", a)]], d[[paste0("sef_", a)]], fk))) |>
                cbind(model = cl$model, n = cl$n, ev = cl$ev, eff = cl$eff, hr = cl$hr, background = a, focal = a == focal_of(cl$model),
                      truth = truth, mean_events = mean(d$events), reps = nrow(d), n_tested = sum(tested),
                      ml_infinite = sum(inf), ml_infinite_share = if (sum(tested)) sum(inf) / sum(tested) else NA) |>
                transform(rel_bias = ifelse(truth != 0, (mean_est - truth) / truth, NA), abs_bias = mean_est - truth, se_ratio = mean_se / emp_sd)
        }))
    }))
    bias <- bias[, c("model", "n", "ev", "eff", "hr", "background", "focal", "truth", "estimator", "reps", "n_used", "n_tested",
                     "ml_infinite", "ml_infinite_share", "mean_events", "mean_est", "median_est", "rel_bias", "abs_bias", "emp_sd",
                     "mean_se", "se_ratio", "coverage")]
    # estimators in a fixed order (the pipeline's one-step first, then the exact and Firth refits), not alphabetical
    EST_ORDER <- c("one-step (V^-1 U, model SE)", "one-step (p-consistent SE_P)", "exact coxph", "Firth coxph")
    bias <- bias[order(bias$model, bias$n, bias$eff, bias$hr, bias$background, -bias$ev, match(bias$estimator, EST_ORDER)), ]
    writet(bias, "bias_coverage.tsv")
    fb <- subset(bias, focal & eff == "focal" & estimator != "one-step (p-consistent SE_P)")
    if (nrow(fb)) {
        fb$Estimator <- ifelse(grepl("exact", fb$estimator), "exact coxph", ifelse(grepl("Firth", fb$estimator), "Firth coxph", "one-step (pipeline)"))
        fb$N <- factor(fb$n)
        p <- ggplot(fb, aes(ev, rel_bias, colour = Estimator, linetype = N)) + geom_hline(yintercept = 0, colour = "grey50") +
            geom_line() + geom_point(size = 1.4) + facet_grid(paste("HR", hr) ~ model) +
            scale_colour_manual(values = c(`exact coxph` = PAL[["teal"]], `one-step (pipeline)` = PAL[["orange"]], `Firth coxph` = PAL[["plum"]])) +
            scale_x_continuous(breaks = c(0.05, 0.1, 0.18, 0.3, 0.6)) +
            scale_y_continuous(labels = scales::percent) + labs(x = "event fraction", y = "relative bias of BETA on the focal background",
            title = "A. Bias of the per-background log HR: pipeline one-step vs exact refit", subtitle = "focal-only effect; focal = AMR (LAT3), AFR (CAR3, AFAM2)") + theme_tte
        save_fig(p, "A_bias_vs_events")
        fc <- subset(bias, focal & eff == "focal")
        fc$N <- factor(fc$n)
        p <- ggplot(fc, aes(ev, coverage, colour = estimator, linetype = N)) + geom_hline(yintercept = 0.95, colour = "grey50") +
            geom_line() + geom_point(size = 1.4) + facet_grid(paste("HR", hr) ~ model) +
            scale_colour_manual(values = c(`exact coxph` = PAL[["teal"]], `one-step (V^-1 U, model SE)` = PAL[["orange"]],
                                           `one-step (p-consistent SE_P)` = PAL[["forest"]], `Firth coxph` = PAL[["plum"]])) +
            scale_x_continuous(breaks = c(0.05, 0.1, 0.18, 0.3, 0.6)) +
            labs(x = "event fraction", y = "95% CI coverage (focal background)", title = "A. Coverage of the 95% CI", colour = NULL) + theme_tte
        save_fig(p, "A_coverage_vs_events")
    }
    k <- subset(bias, model == "LAT3" & eff == "focal" & hr == 1.5 & focal & n == max(bias$n[bias$model == "LAT3"]) & estimator != "one-step (p-consistent SE_P)")
    if (nrow(k)) {
        add("## A. Bias and coverage (LAT3, AMR-only HR 1.5, n = ", k$n[1], ", AMR background)\n")
        w <- reshape(k[, c("ev", "estimator", "rel_bias", "coverage")], idvar = "ev", timevar = "estimator", direction = "wide")
        names(w) <- sub("rel_bias.", "rel. bias, ", sub("coverage.", "coverage, ", names(w)))
        add(md_table(w[order(-w$ev), ]))
    }
    rng <- function(e) { x <- subset(bias, focal & eff == "focal" & grepl(e, estimator)); if (!nrow(x)) return("(none)")
        sprintf("%+.0f%% to %+.0f%%", 100 * min(x$rel_bias, na.rm = TRUE), 100 * max(x$rel_bias, na.rm = TRUE)) }
    crng <- function(e) { x <- fb$coverage[grepl(e, fb$estimator)]; if (!length(x)) return("(none)")
        sprintf("%.2f-%.2f", min(x, na.rm = TRUE), max(x, na.rm = TRUE)) }
    add("Over every model, N, HR and event fraction (focal background, focal-only effect): one-step relative bias ",
        rng("one-step \\(V"), "; exact ", rng("exact"), "; Firth ", rng("Firth"), ". Coverage one-step ", crng("one-step"),
        ", exact ", crng("exact"), ", Firth ", crng("Firth"), ".\n")
    # Where the ML estimate does not exist: per background, the share of replicates (among those whose background
    # passed the MAC gate) in which the exact coxph BETA ran off to infinity. Those replicates are left out of that
    # background's exact rows only; the Firth estimate exists in all of them.
    ki <- subset(bias, estimator == "exact coxph" & eff == "focal" & hr == 1.5 & ev <= 0.10)
    if (nrow(ki)) {
        ki$v <- sprintf("%.0f%% (%d/%d)", 100 * ki$ml_infinite_share, ki$ml_infinite, ki$n_tested)
        ki$cellx <- sprintf("%s, n %d, events %.0f%%", ki$model, ki$n, 100 * ki$ev)
        w <- reshape(ki[, c("cellx", "background", "v")], idvar = "cellx", timevar = "background", direction = "wide")
        names(w) <- sub("^v\\.", "", names(w)); names(w)[1] <- "cell (focal-only HR 1.5)"
        add("\nThe exact (ML) estimate does not exist in a share of replicates at low events: no event (or no non-event) among a ",
            "sparse background's carriers sends its coxph BETA to infinity (|BETA| >= 10 or SE >= 5 here). Share of replicates, per ",
            "background, among those whose background passed the MAC gate (that background's exact rows leave them out; the Firth ",
            "estimate exists in all of them; tables/bias_coverage.tsv, ml_infinite_share):\n")
        add(md_table(w))
        add("Largest share over the whole A grid: ", sprintf("%.0f%%", 100 * max(bias$ml_infinite_share[bias$estimator == "exact coxph"], na.rm = TRUE)), ".\n")
    }
}

# ---------------------------------------------------------------------------
# B. Null calibration at low event fractions (sim_tractor.R), pooled over shards
# ---------------------------------------------------------------------------
cellB <- by_fam("B")
calib <- NULL
oe_row <- function(p, a) {
    p <- p[!is.na(p)]; n <- length(p); o <- sum(p < a)
    ci <- if (n > 0) suppressWarnings(binom.test(o, n, a)$conf.int) / a else c(NA, NA)
    data.frame(tests = n, alpha = a, observed = o, expected = n * a, oe = if (n > 0) o / (n * a) else NA, oe_lo = ci[1], oe_hi = ci[2])
}
if (length(cellB)) {
    key <- vapply(cellB, function(r) paste(r$cell$n, r$cell$ev, r$cell$base_maf), "")
    calib <- do.call(rbind, lapply(split(cellB, key), function(rr) {
        cl <- rr[[1]]$cell
        one <- do.call(rbind, lapply(rr, `[[`, "one")); jnt <- do.call(rbind, lapply(rr, `[[`, "joint"))
        jnt <- jnt[jnt$df >= 2, ]; arf <- do.call(rbind, lapply(rr, `[[`, "allrefit"))
        # sim_tractor.R gates at MAC 5 (below the pipeline's 10) so the validity floor can be read off by MAC. The 1-df
        # rows here use only the tests the PIPELINE would run: MAC >= 10 (its --mac_min); "(MAC >= 20)" rows add the
        # TESTABLE floor. The joint-test rows cannot be re-gated (sim_tractor.R does not keep each dose term's MAC):
        # they include dose terms with MAC 5-9, which the pipeline would leave out (the mac_gate column says which).
        tests <- list(); gate <- c()
        for (t in unique(one$test)) {
            g10 <- one$test == t & one$mac >= 10; g20 <- one$test == t & one$mac >= 20
            tests[[paste0("P_", t, " SPA")]] <- one$p_spa[g10]; gate[paste0("P_", t, " SPA")] <- ">= 10 (pipeline)"
            tests[[paste0("P_", t, " normal")]] <- one$p_normal[g10]; gate[paste0("P_", t, " normal")] <- ">= 10 (pipeline)"
            tests[[paste0("P_", t, " SPA (MAC >= 20)")]] <- one$p_spa[g20]; gate[paste0("P_", t, " SPA (MAC >= 20)")] <- ">= 20 (TESTABLE floor)"
        }
        tests[["P_JOINT score"]] <- jnt$p_score; tests[["P_JOINT reported (refit below 1e-4)"]] <- jnt$p_reported
        tests[["P_JOINT_ACAT"]] <- jnt$p_acat
        gate[c("P_JOINT score", "P_JOINT reported (refit below 1e-4)", "P_JOINT_ACAT")] <- ">= 5 (sim_tractor.R)"
        if (!is.null(arf)) { tests[["refit ML LRT (unscreened)"]] <- arf$p_ml; tests[["refit Firth LRT (unscreened)"]] <- arf$p_firth
                             gate[c("refit ML LRT (unscreened)", "refit Firth LRT (unscreened)")] <- ">= 5 (sim_tractor.R)" }
        do.call(rbind, lapply(names(tests), function(nm) do.call(rbind, lapply(c(1e-2, 1e-3, 1e-4), function(a)
            cbind(n = cl$n, ev = cl$ev, base_maf = cl$base_maf, shards = length(rr), events = round(mean(sapply(rr, `[[`, "events"))),
                  test = nm, mac_gate = gate[[nm]], oe_row(tests[[nm]], a))))))
    }))
    writet(calib, "null_calibration.tsv")
    cb <- calib; cb$cellx <- sprintf("n %d, events %.0f%%", cb$n, 100 * cb$ev); cb$MAF <- factor(cb$base_maf)
    cb$oe_plot <- pmax(cb$oe, 0.02); cb$lo_plot <- pmax(cb$oe_lo, 0.02); cb$hi_plot <- pmin(pmax(cb$oe_hi, 0.02), 50)
    p <- ggplot(cb, aes(test, oe_plot, colour = MAF)) + geom_hline(yintercept = 1, colour = "grey50") +
        geom_pointrange(aes(ymin = lo_plot, ymax = hi_plot), position = position_dodge(width = 0.5), size = 0.25) +
        scale_y_log10() + coord_flip() + facet_grid(paste("alpha", alpha) ~ cellx) + scale_colour_manual(values = unname(PAL[c("teal", "orange")])) +
        labs(x = NULL, y = "observed / expected (95% CI; log scale; 0 shown at 0.02)", colour = "base MAF",
             title = "B. Null calibration of the Tractor survival tests at low event fractions") + theme_tte
    save_fig(p, "B_calibration_oe", w = 14, h = 9)
    k <- subset(calib, alpha == 1e-4 & test %in% c("P_TOTAL SPA", "P_AMR SPA", "P_AMR normal", "P_JOINT score", "P_JOINT reported (refit below 1e-4)", "P_JOINT_ACAT"))
    if (nrow(k)) {
        k$cellx <- sprintf("n %d, ev %.2f, MAF %.2f", k$n, k$ev, k$base_maf); k$v <- sprintf("%.2f [%.2f-%.2f]", k$oe, k$oe_lo, k$oe_hi)
        w <- reshape(k[, c("cellx", "test", "v")], idvar = "cellx", timevar = "test", direction = "wide"); names(w) <- sub("^v\\.", "", names(w))
        add("\n## B. Null calibration, O/E at 1e-4 [95% CI] (sim_tractor.R, LAT3-like 3-way)\n"); add(md_table(w))
    }
    add("\nThe 1-df rows (P_TOTAL, P_<anc>) count only tests at MAC >= 10, the pipeline's gate (tables/null_calibration.tsv also ",
        "has MAC >= 20 rows). The P_JOINT rows cannot be re-gated: sim_tractor.R tests dose terms down to MAC 5, so its joint ",
        "tests include terms the pipeline would leave out (column mac_gate).\n")
    ku <- subset(calib, alpha == 0.01 & grepl("unscreened", test))
    if (nrow(ku)) {
        ku$cellx <- sprintf("n %d, ev %.2f, MAF %.2f", ku$n, ku$ev, ku$base_maf); ku$v <- sprintf("%.2f [%.2f-%.2f] (%d tests)", ku$oe, ku$oe_lo, ku$oe_hi, ku$tests)
        w <- reshape(ku[, c("cellx", "test", "v")], idvar = "cellx", timevar = "test", direction = "wide"); names(w) <- sub("^v\\.", "", names(w))
        add("\nThe refit's own null calibration, unscreened (O/E at 0.01): the only null evidence for the layered rule of section E, ",
            "whose own type I error has NOT been simulated (B refits only the screened variants plus these few hundred per shard, ",
            "which cannot resolve 1e-4).\n")
        add(md_table(w))
    }
}

# ---------------------------------------------------------------------------
# C. Proportional hazards
# ---------------------------------------------------------------------------
cellC <- by_fam("C")
if (length(cellC)) {
    ph <- do.call(rbind, lapply(cellC, function(r) {
        d <- r$reps; cl <- r$cell; ok <- d$exact_ok == 1
        terms <- c(grep("^zph_", names(d), value = TRUE))
        scr <- pmin(d$p_tot, d$p_acat, na.rm = TRUE)     # the screen: whichever of the two ran (NA only if neither did)
        # the truth comes from the cell: log(cell HR) throughout under PH; under "early" / "late" it is log(cell HR) in
        # one half of follow-up (before / after t*) and 0 in the other
        cbind(model = cl$model, n = cl$n, ev = cl$ev, scenario = cl$ph, hr = cl$hr, truth_log_hr = log(cl$hr), reps = nrow(d), mean_events = mean(d$events),
              do.call(rbind, lapply(terms, function(t) data.frame(term = sub("^zph_", "", t), zph_reject_05 = mean(d[[t]][ok] < 0.05, na.rm = TRUE)))),
              mean_exact_beta_AMR = mean(d$bx_AMR[exact_keep(d, "AMR")], na.rm = TRUE), mean_onestep_beta_AMR = mean(d$b1_AMR, na.rm = TRUE),
              screen_1e4 = pw(scr, 1e-4), screen_1e5 = pw(scr, 1e-5), screen_5e6 = pw(scr, 5e-6),
              power_lrt_5e8 = pw(d$p_lrt, 5e-8), power_amr_spa_5e8 = pw(d$p_AMR, 5e-8))
    }))
    ph$scenario <- factor(ph$scenario, c("PH", "early", "late"))
    writet(ph, "ph_check.tsv")
    # curve labels from each cell's own HR (never a hard-coded value)
    scen_label <- function(sc, hr) ifelse(sc == "PH", sprintf("PH, HR %g (type I error)", hr),
                                          ifelse(sc == "early", sprintf("HR %g then 1 (power)", hr), sprintf("HR 1 then %g (power)", hr)))
    ph$Scenario <- scen_label(as.character(ph$scenario), ph$hr)
    sc_cols <- setNames(c(PH = PAL[["navy"]], early = PAL[["orange"]], late = PAL[["plum"]])[as.character(ph$scenario)], ph$Scenario)
    sc_cols <- sc_cols[!duplicated(names(sc_cols))]
    p <- ggplot(ph, aes(ev, zph_reject_05, colour = Scenario)) + geom_hline(yintercept = 0.05, colour = "grey50") + geom_line() + geom_point() +
        facet_wrap(~ term) +
        scale_colour_manual(values = sc_cols) +
        scale_x_continuous(breaks = c(0.1, 0.18, 0.3)) +
        labs(x = "event fraction", y = "cox.zph rejection rate at 0.05", colour = NULL,
             title = "C. Proportional-hazards check on the exact refit (LAT3, n 3000, AMR-dose effect)") + theme_tte
    save_fig(p, "C_ph_rejection")
    k <- subset(ph, term %in% c("AMR", "global"))      # the term is written "global" (from zph_global)
    k <- k[order(k$scenario, -k$ev, k$term), c("scenario", "hr", "ev", "term", "zph_reject_05", "truth_log_hr", "mean_exact_beta_AMR", "screen_1e5", "power_lrt_5e8")]
    add("\n## C. Proportional hazards: cox.zph rejection at 0.05 (PH: type I; early / late: power); exact beta under non-PH; screen and refit power\n")
    tr <- unique(ph[, c("scenario", "hr")]); tr <- tr[order(tr$scenario), ]
    add("Truth (AMR dose, from the cells): ", paste(sprintf("%s: log HR %.3f (HR %g)%s", tr$scenario, log(tr$hr), tr$hr,
        ifelse(tr$scenario == "PH", " throughout", ifelse(tr$scenario == "early", " before t*, 0 after", " after t*, 0 before"))), collapse = "; "),
        ". Under non-PH the exact beta estimates an events-weighted average of the two periods' log HRs (truth_log_hr in one, 0 in ",
        "the other), so it lies between 0 and truth_log_hr.\n\n")
    add(md_table(k))
}

# ---------------------------------------------------------------------------
# D. Tractor vs ancestry-stratified GWAS
# ---------------------------------------------------------------------------
cellD <- by_fam("D")
if (length(cellD)) {
    meth <- c("stratified, meta of exact coxph" = "p_meta", "stratified, meta of one-step + SE_P" = "p_meta1",
              "Tractor admixed only, P_AMR (SPA)" = "adm_p_AMR", "Tractor admixed only, P_JOINT_ACAT" = "adm_p_acat",
              "Tractor admixed only, P_JOINT" = "adm_p_joint", "Tractor admixed only, exact LRT" = "adm_p_lrt",
              "Tractor pooled, P_AMR (SPA)" = "pool_p_AMR", "Tractor pooled, P_JOINT_ACAT" = "pool_p_acat",
              "Tractor pooled, P_JOINT" = "pool_p_joint", "Tractor pooled, exact LRT" = "pool_p_lrt", "standard pooled total dose (SPA)" = "pool_p_tot")
    tvs <- do.call(rbind, lapply(cellD, function(r) { d <- r$reps; cl <- r$cell
        do.call(rbind, lapply(names(meth), function(m) do.call(rbind, lapply(ALPHAS, function(a)
            data.frame(eff = cl$eff, hr = cl$hr, ev = cl$ev, reps = nrow(d), mean_events = mean(d$events), method = m, alpha = a,
                       power = pw(d[[meth[[m]]]], a)))))) }))
    writet(tvs, "tractor_vs_stratified.tsv")
    est <- c("stratified meta (exact, total dose)" = "meta_b", "stratified meta (one-step, total dose)" = "meta1_b",
             "Tractor admixed, one-step BETA_AMR" = "adm_b1_AMR", "Tractor admixed, exact BETA_AMR" = "adm_bx_AMR",
             "Tractor pooled, one-step BETA_AMR" = "pool_b1_AMR", "Tractor pooled, exact BETA_AMR" = "pool_bx_AMR",
             "standard pooled, one-step BETA_TOTAL" = "pool_tot_b1")
    tb <- do.call(rbind, lapply(cellD, function(r) { d <- r$reps; cl <- r$cell
        do.call(rbind, lapply(names(est), function(m) { x <- d[[est[[m]]]]; x <- x[!is.na(x) & abs(x) < 10]
            data.frame(eff = cl$eff, hr = cl$hr, ev = cl$ev, estimate = m, truth_AMR = d$true_AMR[1], truth_EUR = d$true_EUR[1],
                       mean_est = mean(x), rel_bias_vs_AMR = (mean(x) - d$true_AMR[1]) / d$true_AMR[1], emp_sd = sd(x), n_used = length(x)) })) }))
    writet(tb, "tractor_vs_stratified_bias.tsv")
    figm <- c("stratified, meta of exact coxph", "Tractor admixed only, P_AMR (SPA)", "Tractor admixed only, P_JOINT_ACAT",
              "Tractor pooled, P_AMR (SPA)", "Tractor pooled, P_JOINT_ACAT", "standard pooled total dose (SPA)")
    tf <- subset(tvs, method %in% figm); tf$Test <- sub(".*(P_AMR|P_JOINT_ACAT|meta|total).*", "\\1", tf$method)
    tf$Sample <- ifelse(grepl("^stratified", tf$method), "stratified (4 groups)", ifelse(grepl("admixed", tf$method), "admixed only", "everyone pooled"))
    tf$Effect <- sprintf("%s HR %.1f", ifelse(tf$eff == "focal", "AMR-only", "equal"), tf$hr)
    p <- ggplot(tf, aes(-log10(alpha), power, colour = Test, linetype = Sample)) + geom_line() + geom_point(size = 1.4) +
        facet_grid(sprintf("events %.0f%%", 100 * ev) ~ Effect) + scale_colour_manual(values = unname(PAL[c("navy", "orange", "teal", "plum")])) +
        scale_x_continuous(breaks = -log10(ALPHAS), labels = c("5e-8", "1e-6", "1e-4")) + ylim(0, 1) +
        labs(x = "significance threshold", y = "power", title = "D. Tractor vs ancestry-stratified GWAS (LAT3 1500 + AFR, EUR, AMR 300 each)") + theme_tte
    save_fig(p, "D_tractor_vs_stratified")
    # the table also shows the pipeline's own stratified analysis (one-step BETA with SE_P, i.e. from the SPA p-values), so
    # the SPA-based rows can be compared with each other and the Wald / LRT-based ("exact") rows with each other
    k <- subset(tvs, alpha == 5e-8 & method %in% c(figm, "stratified, meta of one-step + SE_P", "Tractor pooled, exact LRT", "Tractor admixed only, exact LRT"))
    k$col <- sprintf("%s HR %.1f, ev %.2f", k$eff, k$hr, k$ev)
    w <- reshape(k[, c("method", "col", "power")], idvar = "method", timevar = "col", direction = "wide"); names(w) <- sub("^power\\.", "", names(w))
    add("\n## D. Tractor vs stratified GWAS: power at 5e-8\n"); add(md_table(w))
    add("Two kinds of test sit in this table. 'exact' rows use coxph's Wald or likelihood-ratio p; P_AMR, P_JOINT_ACAT, the total ",
        "dose (SPA) and the meta of one-step + SE_P use the pipeline's saddlepoint p, which for a real effect is less significant than ",
        "a Wald p (section E). Compare like with like: 'stratified, meta of one-step + SE_P' (the pipeline's stratified analysis) with ",
        "the SPA-based Tractor rows; 'stratified, meta of exact coxph' with the exact rows.\n")
}

# ---------------------------------------------------------------------------
# E. Survival power curves (+ the analytic Schoenfeld / Hsieh-Lavori curve)
# ---------------------------------------------------------------------------
cellE <- by_fam("E")
if (length(cellE)) {
    pws <- do.call(rbind, lapply(cellE, function(r) { d <- r$reps; cl <- r$cell; fo <- focal_of(cl$model)
        scr <- pmin(d$p_tot, d$p_acat, na.rm = TRUE)     # the screen: whichever of the two ran (NA only if neither did)
        pf <- d[[paste0("pw_", fo)]]                      # the exact Wald p of the focal background's dose term
        P <- list(`total dose (SPA)` = d$p_tot, `total dose (exact Wald)` = d$p_tot_wald, `Tractor focal P (SPA)` = d[[paste0("p_", fo)]],
                  `Tractor P_JOINT_ACAT` = d$p_acat, `Tractor P_JOINT (pipeline)` = d$p_joint)
        rows <- do.call(rbind, lapply(names(P), function(m) data.frame(method = m, alpha = ALPHAS, power = sapply(ALPHAS, function(a) pw(P[[m]], a)))))
        # the layered rule (a candidate, not today's pipeline): screen, then the exact refit's p. For the joint test that p
        # is the refit's likelihood-ratio test; for one ancestry it is the exact Wald p of that background's dose term
        lay <- do.call(rbind, lapply(SCREENS, function(s) rbind(
            data.frame(method = sprintf("layered (screen %g, exact LRT)", s), alpha = ALPHAS,
                       power = sapply(ALPHAS, function(a) mean(!is.na(scr) & scr < s & !is.na(d$p_lrt) & d$p_lrt < a))),
            data.frame(method = sprintf("layered (screen %g, exact Wald focal)", s), alpha = ALPHAS,
                       power = sapply(ALPHAS, function(a) mean(!is.na(scr) & scr < s & !is.na(pf) & pf < a))))))
        # Schoenfeld / Hsieh-Lavori: NCP = D x var(G | covariates) x logHR^2, D = the mean number of events and
        # var(G | covariates) = var(G)(1 - R^2), the variance of the total dose left after regressing it on the covariates
        # the Cox model adjusts for (global ancestry, x2). With unequal frequencies by background, global ancestry explains
        # part of G, and 2p(1 - p) would overstate the power. For the total-dose test, so only where the effect is equal on
        # every background (the total dose's HR is then the HR). Old cell files without var_Gres fall back to 2p(1 - p).
        an <- if (cl$eff == "equal") { D <- mean(d$events); p <- mean(d$freq_G)
            vg <- if (!is.null(d$var_Gres)) mean(d$var_Gres) else 2 * p * (1 - p); ncp <- D * vg * log(cl$hr)^2
            data.frame(method = "analytic total dose (Schoenfeld)", alpha = ALPHAS,
                       power = sapply(ALPHAS, function(a) { z <- qnorm(1 - a / 2); pnorm(sqrt(ncp) - z) + pnorm(-sqrt(ncp) - z) })) }
        cbind(model = cl$model, n = cl$n, ev = cl$ev, hr = cl$hr, maf = cl$maf, eff = cl$eff, reps = nrow(d), mean_events = mean(d$events),
              rbind(rows, lay, an)) }))
    writet(pws, "power_survival.tsv")
    figm <- c("total dose (SPA)", "Tractor focal P (SPA)", "Tractor P_JOINT_ACAT", "layered (screen 1e-05, exact LRT)",
              "layered (screen 1e-05, exact Wald focal)", "analytic total dose (Schoenfeld)")
    cols <- setNames(unname(PAL[c("navy", "orange", "teal", "forest", "cyan", "plum")]), figm)
    for (mo in unique(pws$model)) for (ef in unique(pws$eff)) for (mf in unique(pws$maf)) {
        s <- subset(pws, model == mo & eff == ef & maf == mf & alpha == 5e-8 & method %in% figm)
        if (!nrow(s)) next
        s$lt <- ifelse(grepl("analytic", s$method), "analytic", "simulated")
        p <- ggplot(s, aes(n, power, colour = method, linetype = lt)) + geom_line() + geom_point(data = subset(s, lt == "simulated"), size = 1.2) +
            facet_grid(paste("HR", hr) ~ sprintf("events %.0f%%", 100 * ev)) + scale_x_log10(breaks = c(500, 1000, 2000, 4000)) + ylim(0, 1) +
            scale_colour_manual(values = cols) + scale_linetype_manual(values = c(simulated = "solid", analytic = "dashed")) +
            labs(x = "N (log scale)", y = "power at 5e-8", colour = NULL, linetype = NULL,
                 title = sprintf("E. Survival power, %s, %s effect, MAF %s", mo, if (ef == "focal") paste0(focal_of(mo), "-only") else "equal", MAF_LABEL[[mf]])) +
            theme_tte + guides(colour = guide_legend(nrow = 2))
        save_fig(p, sprintf("E_power_survival_%s_%s_%s", mo, ef, mf), w = 10, h = 8)
    }
    # N for 80 % power at 5e-8 (the smallest grid N that reaches it)
    n80 <- function(s) { s <- s[order(s$n), ]; i <- which(s$power >= 0.8); if (length(i)) s$n[i[1]] else NA }
    k <- subset(pws, model == "LAT3" & eff == "focal" & maf == "S1" & alpha == 5e-8 &
                method %in% c("total dose (SPA)", "Tractor focal P (SPA)", "Tractor P_JOINT_ACAT", "layered (screen 1e-05, exact LRT)",
                              "layered (screen 1e-05, exact Wald focal)"))
    # the section heading always (a run without LAT3 focal S1 cells has no N80 table, but its notes below still belong to E)
    add("\n## E. Survival power\n")
    if (nrow(k)) {
        tt <- aggregate(power ~ method + hr + ev, k, length); tt$N80 <- mapply(function(m, h, e) n80(subset(k, method == m & hr == h & ev == e)), tt$method, tt$hr, tt$ev)
        tt$cell <- sprintf("HR %.1f, ev %.2f", tt$hr, tt$ev)
        w <- reshape(tt[, c("cell", "method", "N80")], idvar = "cell", timevar = "method", direction = "wide"); names(w) <- sub("^N80\\.", "", names(w))
        add("Smallest N in the grid (500-4000) with 80% power at 5e-8 (LAT3, AMR-only effect, MAF focal .20 / EUR .05; '-' = not reached):\n\n")
        add(md_table(w))
    }
    add("\nThe layered rows are a candidate rule (screen with min(P_TOTAL, P_JOINT_ACAT), then the exact refit's p: the joint LRT, ",
        "or the focal background's exact Wald p). Their type I error has NOT been simulated: the only null evidence is family B's ",
        "unscreened ML / Firth refit rows, at 0.01. At low events a plain ML refit on a sparse background is where the pipeline ",
        "switches to Firth.\n")
    # Sanity check of the analytic curve. The formula is for a normal-theory test (Wald / score with the model variance),
    # so its like-for-like comparison is the exact Wald test of the total dose; the pipeline's SPA test is shown next to it.
    # Columns are picked by name (not by their order in the reshaped table).
    ks <- subset(pws, eff == "equal" & alpha == 5e-8 &
                 method %in% c("total dose (exact Wald)", "total dose (SPA)", "analytic total dose (Schoenfeld)"))
    if (nrow(ks)) {
        ww <- reshape(ks[, c("model", "n", "ev", "hr", "maf", "method", "power")], idvar = c("model", "n", "ev", "hr", "maf"), timevar = "method", direction = "wide")
        an <- ww[["power.analytic total dose (Schoenfeld)"]]
        sane <- function(sim, keep) { d <- (sim - an)[keep]
            sprintf("median %+.3f, 90%% of cells within %.3f (%d cells)", median(d, na.rm = TRUE), quantile(abs(d), 0.9, na.rm = TRUE), sum(keep)) }
        both <- function(sim) paste0("all MAF scenarios ", sane(sim, rep(TRUE, nrow(ww))),
            if (any(ww$maf == "S3")) paste0("; S3 only (equal frequencies on every background, the cleanest check) ", sane(sim, ww$maf == "S3")) else "")
        add("\nSanity check of the analytic curve (equal-effect cells, total dose at 5e-8; analytic = Hsieh-Lavori with the dose's ",
            "variance left after the covariates). Simulated minus analytic power, for the exact Wald test (a normal-theory test, ",
            "as the formula assumes): ", both(ww[["power.total dose (exact Wald)"]]), ". For the pipeline's SPA test: ",
            both(ww[["power.total dose (SPA)"]]), ".\n")
        add("How to read it: the formula takes the dose's variance at HR 1 (a local-alternative approximation). At HR 1.5 or more on ",
            "a 10-20 % allele the information at the true HR is larger (each risk set weights carriers by the HR), so the Wald power ",
            "is expected ABOVE the curve: the curve is conservative there, closest at HR 1.2. The SPA power is expected below the Wald ",
            "power: the retrospective SPA uses the permutation variance of the score, which a real effect inflates, so for a true ",
            "effect its z is smaller than the model-based z (docs/methods/TTE_SIMULATIONS.md, section 4, E).\n")
    }
}

# ---------------------------------------------------------------------------
# F. MRD (quantitative) power
# ---------------------------------------------------------------------------
cellF <- by_fam("F")
if (length(cellF)) {
    pm <- do.call(rbind, lapply(cellF, function(r) { d <- r$reps; cl <- r$cell; fo <- focal_of(cl$model)
        P <- list(`total dose` = d$p_tot, `Tractor focal P` = d[[paste0("p_", fo)]], `Tractor P_JOINT (score)` = d$p_joint,
                  `Tractor P_JOINT_ACAT` = d$p_acat, `exact joint F-test` = d$p_lrt,
                  `4-level MRD: Tractor focal P` = d[[paste0("l4_p_", fo)]], `4-level MRD: Tractor P_JOINT_ACAT` = d$l4_p_acat)
        cbind(model = cl$model, n = cl$n, h2 = cl$h2, maf = cl$maf, eff = cl$eff, reps = nrow(d),
              do.call(rbind, lapply(names(P), function(m) data.frame(method = m, alpha = ALPHAS, power = sapply(ALPHAS, function(a) pw(P[[m]], a)))))) }))
    writet(pm, "power_mrd.tsv")
    figm <- c("total dose", "Tractor focal P", "Tractor P_JOINT_ACAT", "Tractor P_JOINT (score)", "4-level MRD: Tractor focal P")
    for (ef in unique(pm$eff)) {
        s <- subset(pm, eff == ef & alpha == 5e-8 & method %in% figm)
        if (!nrow(s)) next
        s$MAF <- MAF_LABEL[s$maf]
        p <- ggplot(s, aes(n, power, colour = method)) + geom_line() + geom_point(size = 1.2) +
            facet_grid(sprintf("h2 %.3f", h2) ~ MAF) + scale_x_log10(breaks = c(500, 1000, 2000)) + ylim(0, 1) +
            scale_colour_manual(values = setNames(unname(PAL[c("navy", "orange", "teal", "forest", "plum")]), figm)) +
            labs(x = "N (log scale)", y = "power at 5e-8", colour = NULL, title = sprintf("F. MRD (quantitative) power, LAT3, %s effect", if (ef == "focal") "AMR-only" else "equal")) +
            theme_tte + guides(colour = guide_legend(nrow = 2))
        save_fig(p, sprintf("F_power_mrd_%s", ef), w = 11, h = 8)
    }
    k <- subset(pm, eff == "focal" & maf == "S1" & alpha == 5e-8 & method %in% c("total dose", "Tractor focal P", "Tractor P_JOINT_ACAT", "4-level MRD: Tractor focal P"))
    if (nrow(k)) {
        k$cell <- sprintf("n %d, h2 %.3f", k$n, k$h2)
        w <- reshape(k[, c("cell", "method", "power")], idvar = "cell", timevar = "method", direction = "wide"); names(w) <- sub("^power\\.", "", names(w))
        add("\n## F. MRD power at 5e-8 (LAT3, AMR-only effect, MAF focal .20 / EUR .05)\n"); add(md_table(w))
        lp <- cellF[[1]]$mrd_level_props
        if (!is.null(lp)) add("4-level MRD: the outcome cut at the quantiles giving level shares ", paste(sprintf("%.3f", lp), collapse = " / "),
                              " (lowest level first; a placeholder in sim_tte_grid.R, MRD_LEVEL_PROPS, for the owner to confirm from the cohort).\n")
    }
}

# ---------------------------------------------------------------------------
# SUMMARY.md and the send-back bundle
# ---------------------------------------------------------------------------
mode <- if (any(vapply(cells, function(r) isTRUE(r$smoke), NA))) "SMOKE TEST (3 replicates per cell: the numbers mean nothing)" else
        if (any(vapply(cells, function(r) isTRUE(r$quick), NA))) "QUICK (reduced grid, about a tenth of the replicates: a check that everything runs, not results)" else "full"
list_cells <- function(m) if (nrow(m)) paste0(" (", paste(sprintf("%s: %s", unique(m$family), sapply(unique(m$family), function(f) paste(m$cell_id[m$family == f], collapse = ","))), collapse = "; "), ")") else ""
head_md <- c("# Time-to-event Tractor simulations: summary\n",
             sprintf("Run directory: `%s`  \nMode: %s  \nSummarised: %s  \nCells: %d in the manifest, %d with output, %d missing%s, %d unreadable%s\n",
                     OUT, mode, format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(man), sum(man$present),
                     n_absent, list_cells(missing[missing$status == "missing", ]), n_unread, list_cells(missing[grepl("^unreadable", missing$status), ])),
             "How to read: docs/methods/TTE_SIMULATIONS.md. Tables are in tables/, figures in figures/. ",
             "Monte-Carlo error: with 300 replicates a coverage of 0.95 has SD about 0.013; a power of 0.5 about 0.03 (200 reps: 0.035).\n",
             "The proportional-hazards check (cox.zph) runs in families A and C only; D and E have none.\n")
if (!is.null(tim)) {
    cpu <- sum(tim$secs)      # in minutes below one hour (a quick run's "0.0 h" says nothing)
    head_md <- c(head_md, sprintf("Measured time per cell (s): median %.0f, max %.0f (family %s); total CPU %s.\n",
                                  median(tim$secs), max(tim$secs), tim$family[which.max(tim$secs)],
                                  if (cpu < 3600) sprintf("%.1f min", cpu / 60) else sprintf("%.1f h", cpu / 3600)))
}
writeLines(c(head_md, summary_md), file.path(OUT, "SUMMARY.md"))
cat("wrote SUMMARY.md\n")
tgz <- file.path(OUT, "sendback_tte.tgz")
st <- system2("tar", c("-czf", shQuote(tgz), "-C", shQuote(OUT), "SUMMARY.md", "tables", "figures"))
if (st != 0) stop("tar exited with status ", st)
cat(sprintf("wrote %s (%.0f kB)\n", tgz, file.size(tgz) / 1024))
