#!/usr/bin/env Rscript
# ============================================================================
# summarise_tte_grid.R: tables, figures and a one-screen digest of the time-to-event simulation grid
# ============================================================================
#   Rscript tests/sim/summarise_tte_grid.R --out <run dir>
# Reads <run dir>/cells.tsv (the manifest slurm/submit_tte_sims.sh wrote) and every cell output
# <run dir>/cells/<family>/<family>_<cell>.rds that tests/sim/sim_tte_grid.R wrote. A cell whose output is
# missing (its task failed, timed out or has not run) is LISTED, on screen, in tables/missing_cells.tsv and in
# SUMMARY.md, and the rest is summarised without it.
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

PAL <- c(navy = "#0E2841", teal = "#156082", orange = "#E97132", forest = "#196B24", plum = "#A02B93")
ALPHAS <- c(5e-8, 1e-6, 1e-4)
SCREENS <- c(1e-4, 1e-5, 5e-6)
MAF_LABEL <- c(S1 = "focal .20 / EUR .05", S2 = "focal .10 / EUR .01", S3 = "equal .10 / .10", S4 = "focal .05 / EUR .20")
focal_of <- function(model) ifelse(model %in% c("LAT3", "MIXED"), "AMR", "AFR")

# ---------------------------------------------------------------------------
# Read the manifest and the cells; list what is missing
# ---------------------------------------------------------------------------
man <- read.delim(file.path(OUT, "cells.tsv"), stringsAsFactors = FALSE)
man$file <- file.path(OUT, "cells", man$family, sprintf("%s_%04d.rds", man$family, man$cell_id))
man$present <- file.exists(man$file)
missing <- man[!man$present, setdiff(names(man), c("file", "present"))]
write.table(missing, file.path(TAB, "missing_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("cells in the manifest: %d; with output: %d; missing: %d\n", nrow(man), sum(man$present), nrow(missing)))
if (nrow(missing)) {
    cat("MISSING cells (family, cell_id):\n")
    for (f in unique(missing$family)) cat(sprintf("  %s: %s\n", f, paste(missing$cell_id[missing$family == f], collapse = ", ")))
}
cells <- lapply(man$file[man$present], readRDS)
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
            exact_ok <- d$exact_ok == 1 & d$exact_warn == 0 & abs(d[[paste0("bx_", a)]]) < 10   # converged, finite fits
            rbind(cbind(estimator = "one-step (V^-1 U, model SE)", est(d[[paste0("b1_", a)]], d[[paste0("se1_", a)]], TRUE)),
                  cbind(estimator = "one-step (p-consistent SE_P)", est(d[[paste0("b1_", a)]], d[[paste0("sep_", a)]], TRUE)),
                  cbind(estimator = "exact coxph", est(d[[paste0("bx_", a)]], d[[paste0("sex_", a)]], exact_ok))) |>
                cbind(model = cl$model, n = cl$n, ev = cl$ev, eff = cl$eff, hr = cl$hr, background = a, focal = a == focal_of(cl$model),
                      truth = truth, mean_events = mean(d$events), reps = nrow(d), exact_unstable = sum(!exact_ok)) |>
                transform(rel_bias = ifelse(truth != 0, (mean_est - truth) / truth, NA), abs_bias = mean_est - truth, se_ratio = mean_se / emp_sd)
        }))
    }))
    bias <- bias[, c("model", "n", "ev", "eff", "hr", "background", "focal", "truth", "estimator", "reps", "n_used", "exact_unstable",
                     "mean_events", "mean_est", "median_est", "rel_bias", "abs_bias", "emp_sd", "mean_se", "se_ratio", "coverage")]
    bias <- bias[order(bias$model, bias$n, bias$eff, bias$hr, bias$background, -bias$ev, bias$estimator), ]
    writet(bias, "bias_coverage.tsv")
    fb <- subset(bias, focal & eff == "focal" & estimator != "one-step (p-consistent SE_P)")
    if (nrow(fb)) {
        fb$Estimator <- ifelse(grepl("exact", fb$estimator), "exact coxph", "one-step (pipeline)"); fb$N <- factor(fb$n)
        p <- ggplot(fb, aes(ev, rel_bias, colour = Estimator, linetype = N)) + geom_hline(yintercept = 0, colour = "grey50") +
            geom_line() + geom_point(size = 1.4) + facet_grid(paste("HR", hr) ~ model) +
            scale_colour_manual(values = unname(PAL[c("teal", "orange")])) + scale_x_continuous(breaks = c(0.05, 0.1, 0.18, 0.3, 0.6)) +
            scale_y_continuous(labels = scales::percent) + labs(x = "event fraction", y = "relative bias of BETA on the focal background",
            title = "A. Bias of the per-background log HR: pipeline one-step vs exact refit", subtitle = "focal-only effect; focal = AMR (LAT3), AFR (CAR3, AFAM2)") + theme_tte
        save_fig(p, "A_bias_vs_events")
        fc <- subset(bias, focal & eff == "focal")
        fc$N <- factor(fc$n)
        p <- ggplot(fc, aes(ev, coverage, colour = estimator, linetype = N)) + geom_hline(yintercept = 0.95, colour = "grey50") +
            geom_line() + geom_point(size = 1.4) + facet_grid(paste("HR", hr) ~ model) +
            scale_colour_manual(values = unname(PAL[c("forest", "orange", "teal")])) + scale_x_continuous(breaks = c(0.05, 0.1, 0.18, 0.3, 0.6)) +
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
    rng <- function(e) { x <- subset(bias, focal & eff == "focal" & grepl(e, estimator)); sprintf("%+.0f%% to %+.0f%%", 100 * min(x$rel_bias, na.rm = TRUE), 100 * max(x$rel_bias, na.rm = TRUE)) }
    add("Over every model, N, HR and event fraction (focal background, focal-only effect): one-step relative bias ",
        rng("one-step \\(V"), "; exact ", rng("exact"), ". Coverage one-step ",
        sprintf("%.2f-%.2f", min(fb$coverage[grepl("one-step", fb$estimator)]), max(fb$coverage[grepl("one-step", fb$estimator)])),
        ", exact ", sprintf("%.2f-%.2f", min(fb$coverage[grepl("exact", fb$estimator)]), max(fb$coverage[grepl("exact", fb$estimator)])), ".\n")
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
        tests <- list()
        for (t in unique(one$test)) {
            tests[[paste0("P_", t, " SPA")]] <- one$p_spa[one$test == t]
            tests[[paste0("P_", t, " normal")]] <- one$p_normal[one$test == t]
        }
        tests[["P_JOINT score"]] <- jnt$p_score; tests[["P_JOINT reported (refit below 1e-4)"]] <- jnt$p_reported
        tests[["P_JOINT_ACAT"]] <- jnt$p_acat
        if (!is.null(arf)) { tests[["refit ML LRT (unscreened)"]] <- arf$p_ml; tests[["refit Firth LRT (unscreened)"]] <- arf$p_firth }
        do.call(rbind, lapply(names(tests), function(nm) do.call(rbind, lapply(c(1e-2, 1e-3, 1e-4), function(a)
            cbind(n = cl$n, ev = cl$ev, base_maf = cl$base_maf, shards = length(rr), events = round(mean(sapply(rr, `[[`, "events"))),
                  test = nm, oe_row(tests[[nm]], a))))))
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
}

# ---------------------------------------------------------------------------
# C. Proportional hazards
# ---------------------------------------------------------------------------
cellC <- by_fam("C")
if (length(cellC)) {
    ph <- do.call(rbind, lapply(cellC, function(r) {
        d <- r$reps; cl <- r$cell; ok <- d$exact_ok == 1
        terms <- c(grep("^zph_", names(d), value = TRUE))
        cbind(model = cl$model, n = cl$n, ev = cl$ev, scenario = cl$ph, reps = nrow(d), mean_events = mean(d$events),
              do.call(rbind, lapply(terms, function(t) data.frame(term = sub("^zph_", "", t), zph_reject_05 = mean(d[[t]][ok] < 0.05, na.rm = TRUE)))),
              mean_exact_beta_AMR = mean(d$bx_AMR[ok & d$exact_warn == 0], na.rm = TRUE), mean_onestep_beta_AMR = mean(d$b1_AMR, na.rm = TRUE),
              log_hr_PH = log(1.5), log_hr_piece = log(2),
              screen_1e4 = pw(pmin(d$p_tot, d$p_acat), 1e-4), screen_1e5 = pw(pmin(d$p_tot, d$p_acat), 1e-5), screen_5e6 = pw(pmin(d$p_tot, d$p_acat), 5e-6),
              power_lrt_5e8 = pw(d$p_lrt, 5e-8), power_amr_spa_5e8 = pw(d$p_AMR, 5e-8))
    }))
    ph$scenario <- factor(ph$scenario, c("PH", "early", "late"))
    writet(ph, "ph_check.tsv")
    ph$Scenario <- c(PH = "PH, HR 1.5 (type I error)", early = "HR 2 then 1 (power)", late = "HR 1 then 2 (power)")[as.character(ph$scenario)]
    p <- ggplot(ph, aes(ev, zph_reject_05, colour = Scenario)) + geom_hline(yintercept = 0.05, colour = "grey50") + geom_line() + geom_point() +
        facet_wrap(~ term) + scale_colour_manual(values = unname(PAL[c("navy", "orange", "plum")])) + scale_x_continuous(breaks = c(0.1, 0.18, 0.3)) +
        labs(x = "event fraction", y = "cox.zph rejection rate at 0.05", colour = NULL,
             title = "C. Proportional-hazards check on the exact refit (LAT3, n 3000, AMR-dose effect)") + theme_tte
    save_fig(p, "C_ph_rejection")
    k <- subset(ph, term %in% c("AMR", "GLOBAL"))
    k <- k[order(k$scenario, -k$ev), c("scenario", "ev", "term", "zph_reject_05", "mean_exact_beta_AMR", "screen_1e5", "power_lrt_5e8")]
    add("\n## C. Proportional hazards: cox.zph rejection at 0.05 (PH: type I; early / late: power); exact beta under non-PH; screen and refit power\n")
    add("Truth: log HR ", sprintf("%.3f", log(1.5)), " under PH; ", sprintf("%.3f", log(2)), " in one half of follow-up and 0 in the other otherwise.\n\n")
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
    k <- subset(tvs, alpha == 5e-8 & method %in% c(figm, "Tractor pooled, exact LRT", "Tractor admixed only, exact LRT"))
    k$col <- sprintf("%s HR %.1f, ev %.2f", k$eff, k$hr, k$ev)
    w <- reshape(k[, c("method", "col", "power")], idvar = "method", timevar = "col", direction = "wide"); names(w) <- sub("^power\\.", "", names(w))
    add("\n## D. Tractor vs stratified GWAS: power at 5e-8\n"); add(md_table(w))
}

# ---------------------------------------------------------------------------
# E. Survival power curves (+ the analytic Schoenfeld / Hsieh-Lavori curve)
# ---------------------------------------------------------------------------
cellE <- by_fam("E")
if (length(cellE)) {
    pws <- do.call(rbind, lapply(cellE, function(r) { d <- r$reps; cl <- r$cell; fo <- focal_of(cl$model)
        scr <- pmin(d$p_tot, d$p_acat)
        P <- list(`total dose (SPA)` = d$p_tot, `total dose (exact Wald)` = d$p_tot_wald, `Tractor focal P (SPA)` = d[[paste0("p_", fo)]],
                  `Tractor P_JOINT_ACAT` = d$p_acat, `Tractor P_JOINT (pipeline)` = d$p_joint)
        rows <- do.call(rbind, lapply(names(P), function(m) data.frame(method = m, alpha = ALPHAS, power = sapply(ALPHAS, function(a) pw(P[[m]], a)))))
        lay <- do.call(rbind, lapply(SCREENS, function(s) data.frame(method = sprintf("layered (screen %g, exact LRT)", s), alpha = ALPHAS,
                                                                     power = sapply(ALPHAS, function(a) mean(!is.na(scr) & scr < s & !is.na(d$p_lrt) & d$p_lrt < a)))))
        # Schoenfeld / Hsieh-Lavori: NCP = D x 2p(1 - p) x logHR^2, D = expected events, p = the pooled ALT frequency;
        # for the total-dose test, so only where the effect is equal on every background (the total dose's HR is then the HR)
        an <- if (cl$eff == "equal") { D <- mean(d$events); p <- mean(d$freq_G); ncp <- D * 2 * p * (1 - p) * log(cl$hr)^2
            data.frame(method = "analytic total dose (Schoenfeld)", alpha = ALPHAS,
                       power = sapply(ALPHAS, function(a) { z <- qnorm(1 - a / 2); pnorm(sqrt(ncp) - z) + pnorm(-sqrt(ncp) - z) })) }
        cbind(model = cl$model, n = cl$n, ev = cl$ev, hr = cl$hr, maf = cl$maf, eff = cl$eff, reps = nrow(d), mean_events = mean(d$events),
              rbind(rows, lay, an)) }))
    writet(pws, "power_survival.tsv")
    figm <- c("total dose (SPA)", "Tractor focal P (SPA)", "Tractor P_JOINT_ACAT", "layered (screen 1e-05, exact LRT)", "analytic total dose (Schoenfeld)")
    cols <- setNames(unname(PAL[c("navy", "orange", "teal", "forest", "plum")]), figm)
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
                method %in% c("total dose (SPA)", "Tractor focal P (SPA)", "Tractor P_JOINT_ACAT", "layered (screen 1e-05, exact LRT)"))
    if (nrow(k)) {
        tt <- aggregate(power ~ method + hr + ev, k, length); tt$N80 <- mapply(function(m, h, e) n80(subset(k, method == m & hr == h & ev == e)), tt$method, tt$hr, tt$ev)
        tt$cell <- sprintf("HR %.1f, ev %.2f", tt$hr, tt$ev)
        w <- reshape(tt[, c("cell", "method", "N80")], idvar = "cell", timevar = "method", direction = "wide"); names(w) <- sub("^N80\\.", "", names(w))
        add("\n## E. Survival power: smallest N in the grid (500-4000) with 80% power at 5e-8 (LAT3, AMR-only effect, MAF focal .20 / EUR .05; '-' = not reached)\n")
        add(md_table(w))
    }
    ks <- subset(pws, eff == "equal" & alpha == 5e-8 & method %in% c("total dose (SPA)", "analytic total dose (Schoenfeld)"))
    if (nrow(ks)) {
        ww <- reshape(ks[, c("model", "n", "ev", "hr", "maf", "method", "power")], idvar = c("model", "n", "ev", "hr", "maf"), timevar = "method", direction = "wide")
        names(ww) <- c("model", "n", "ev", "hr", "maf", "sim", "analytic")
        add("\nSanity check (equal-effect cells, total dose at 5e-8): simulated minus analytic power, median ", sprintf("%+.3f", median(ww$sim - ww$analytic, na.rm = TRUE)),
            ", 90% of cells within ", sprintf("%.3f", quantile(abs(ww$sim - ww$analytic), 0.9, na.rm = TRUE)), " (", nrow(ww), " cells).\n")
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
    }
}

# ---------------------------------------------------------------------------
# SUMMARY.md and the send-back bundle
# ---------------------------------------------------------------------------
mode <- if (any(vapply(cells, function(r) isTRUE(r$smoke), NA))) "SMOKE TEST (3 replicates per cell: the numbers mean nothing)" else
        if (any(vapply(cells, function(r) isTRUE(r$quick), NA))) "QUICK (reduced grid, about a tenth of the replicates: a check that everything runs, not results)" else "full"
head_md <- c("# Time-to-event Tractor simulations: summary\n",
             sprintf("Run directory: `%s`  \nMode: %s  \nSummarised: %s  \nCells: %d in the manifest, %d with output, %d missing%s\n",
                     OUT, mode, format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(man), sum(man$present), nrow(missing),
                     if (nrow(missing)) paste0(" (", paste(sprintf("%s: %s", unique(missing$family), sapply(unique(missing$family), function(f) paste(missing$cell_id[missing$family == f], collapse = ","))), collapse = "; "), ")") else ""),
             "How to read: docs/methods/TTE_SIMULATIONS.md. Tables are in tables/, figures in figures/. ",
             "Monte-Carlo error: with 300 replicates a coverage of 0.95 has SD about 0.013; a power of 0.5 about 0.03 (200 reps: 0.035).\n")
if (!is.null(tim)) head_md <- c(head_md, sprintf("Measured time per cell (s): median %.0f, max %.0f (family %s); total CPU %.1f h.\n",
                                                 median(tim$secs), max(tim$secs), tim$family[which.max(tim$secs)], sum(tim$secs) / 3600))
writeLines(c(head_md, summary_md), file.path(OUT, "SUMMARY.md"))
cat("wrote SUMMARY.md\n")
tgz <- file.path(OUT, "sendback_tte.tgz")
st <- system2("tar", c("-czf", shQuote(tgz), "-C", shQuote(OUT), "SUMMARY.md", "tables", "figures"))
if (st != 0) stop("tar exited with status ", st)
cat(sprintf("wrote %s (%.0f kB)\n", tgz, file.size(tgz) / 1024))
