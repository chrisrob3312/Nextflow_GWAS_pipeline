#!/usr/bin/env Rscript
# ============================================================================
# summarise.R: the calibration tables of docs/methods/SPA_CORRECTION.md from the simulation outputs
# ============================================================================
#   Rscript tests/sim/summarise.R <dir with std/ tr/ bin/ and power.rds>
# Observed / expected = (number of p < alpha) / (tests x alpha); its Monte-Carlo SD is about 1 / sqrt(expected).
args <- commandArgs(TRUE); dir <- args[1]
oe <- function(p, a) { n <- sum(!is.na(p)); sprintf("%.2f", sum(p < a, na.rm = TRUE) / (n * a)) }
oe_n <- function(p, a) { n <- sum(!is.na(p)); sprintf("%.2f (%d)", sum(p < a, na.rm = TRUE) / (n * a), sum(p < a, na.rm = TRUE)) }
md <- function(df) { df[] <- lapply(df, function(x) if (is.factor(x)) as.character(x) else x)
    cat("| ", paste(names(df), collapse = " | "), " |\n|", paste(rep("---", ncol(df)), collapse = "|"), "|\n", sep = "")
    for (i in seq_len(nrow(df))) cat("| ", paste(unlist(df[i, ]), collapse = " | "), " |\n", sep = ""); cat("\n") }
# the floor is read off MAC and the EXPECTED events among carriers (~ MAC x D / N under the null), never the observed
# count among carriers: that one depends on the association (the null variants with many events among their
# carriers are the extreme ones), so binning on it would select on the outcome
exp_bins <- function(x) cut(x, c(-Inf, 1, 2, 5, 10, Inf), c("<1", "1-2", "2-5", "5-10", "10+"))
thr <- c(1e-3, 1e-4, 1e-5)
# --- standard Cox ---------------------------------------------------------------------------
fs <- list.files(file.path(dir, "std"), "\\.rds$", full.names = TRUE)
if (length(fs)) {
    cat("## Cox, standard model (n, event rate, MAF): O/E normal / retrospective SPA / empirical SPA\n\n")
    rows <- lapply(fs, function(f) { r <- readRDS(f); d <- r$d
        ex <- d$p_normal < 1e-4
        data.frame(n = r$n, events = sprintf("%d (%.0f%%)", r$events, 100 * r$events / r$n), MAF = r$maf, tests = nrow(d),
                   `1e-3` = paste(oe(d$p_normal, 1e-3), oe(d$p_retro, 1e-3), oe(d$p_emp, 1e-3), sep = " / "),
                   `1e-4` = paste(oe(d$p_normal, 1e-4), oe(d$p_retro, 1e-4), oe(d$p_emp, 1e-4), sep = " / "),
                   `1e-5` = paste(oe(d$p_normal, 1e-5), oe(d$p_retro, 1e-5), oe(d$p_emp, 1e-5), sep = " / "),
                   `risk share (normal, 1e-4)` = sprintf("%.2f", mean(d$z[ex] > 0, na.rm = TRUE)), check.names = FALSE) })
    t <- do.call(rbind, rows); t <- t[order(t$n, t$events, t$MAF), ]; md(t)
    all <- do.call(rbind, lapply(fs, function(f) { r <- readRDS(f); cbind(r$d, exp_ev = r$d$mac * r$events / r$n) }))
    cat("Pooled over the grid (", nrow(all), " tests): 1e-6 normal ", oe_n(all$p_normal, 1e-6), ", retrospective ", oe_n(all$p_retro, 1e-6),
        ", empirical ", oe_n(all$p_emp, 1e-6), "\n\n", sep = "")
    cat("### Validity floor (pooled standard-Cox grid): O/E at 1e-3 and 1e-4 by MAC and by events among minor-allele carriers\n\n")
    all$mac_bin <- cut(all$mac, c(0, 4, 9, 19, 49, Inf), c("1-4", "5-9", "10-19", "20-49", "50+"))
    all$ev_bin <- exp_bins(all$exp_ev)
    by <- function(v) do.call(rbind, lapply(split(all, all[[v]], drop = TRUE), function(d) data.frame(bin = d[[v]][1], tests = nrow(d),
        normal = paste(oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), sep = " / "), retrospective = paste(oe(d$p_retro, 1e-3), oe(d$p_retro, 1e-4), sep = " / "),
        empirical = paste(oe(d$p_emp, 1e-3), oe(d$p_emp, 1e-4), sep = " / "), min_p_retro = signif(min(d$p_retro), 2))))
    cat("By MAC:\n\n"); md(by("mac_bin")); cat("By expected events among carriers (MAC x D / N):\n\n"); md(by("ev_bin"))
}
# --- binary standard ------------------------------------------------------------------------
fb <- list.files(file.path(dir, "bin"), "\\.rds$", full.names = TRUE)
if (length(fb)) {
    cat("## Binary, standard model (n, case fraction, MAF): O/E normal / fastSPA\n\n")
    t <- do.call(rbind, lapply(fb, function(f) { r <- readRDS(f); d <- r$d
        data.frame(n = r$n, cases = sprintf("%d (%.0f%%)", r$cases, 100 * r$cases / r$n), MAF = r$maf, tests = nrow(d),
                   `1e-3` = paste(oe(d$p_normal, 1e-3), oe(d$p_spa, 1e-3), sep = " / "), `1e-4` = paste(oe(d$p_normal, 1e-4), oe(d$p_spa, 1e-4), sep = " / "),
                   `1e-5` = paste(oe(d$p_normal, 1e-5), oe(d$p_spa, 1e-5), sep = " / "), check.names = FALSE) }))
    md(t[order(t$n, t$cases, t$MAF), ])
    allb <- do.call(rbind, lapply(fb, function(f) { r <- readRDS(f); cbind(r$d, exp_ev = r$d$mac * r$cases / r$n) })); allb$mac_bin <- cut(allb$mac, c(0, 4, 9, 19, 49, Inf), c("1-4", "5-9", "10-19", "20-49", "50+"))
    allb$ev_bin <- exp_bins(allb$exp_ev)
    cat("Binary, pooled: by MAC (O/E 1e-3 / 1e-4, normal | fastSPA)\n\n")
    md(do.call(rbind, lapply(split(allb, allb$mac_bin, drop = TRUE), function(d) data.frame(MAC = d$mac_bin[1], tests = nrow(d),
        normal = paste(oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), sep = " / "), fastSPA = paste(oe(d$p_spa, 1e-3), oe(d$p_spa, 1e-4), sep = " / ")))))
    cat("Binary, pooled: by expected cases among carriers (MAC x cases / N)\n\n")
    md(do.call(rbind, lapply(split(allb, allb$ev_bin, drop = TRUE), function(d) data.frame(expected_cases = d$ev_bin[1], tests = nrow(d),
        normal = paste(oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), sep = " / "), fastSPA = paste(oe(d$p_spa, 1e-3), oe(d$p_spa, 1e-4), sep = " / ")))))
}
# --- local-ancestry model -------------------------------------------------------------------
ft <- list.files(file.path(dir, "tr"), "\\.rds$", full.names = TRUE)
read_tr <- function(f) { r <- readRDS(f); names(r$one)[1:6] <- c("test", "mac", "ev", "z", "p_normal", "p_spa"); if (is.null(r$one$p_emp)) r$one$p_emp <- NA_real_; r }
if (length(ft)) {
    cat("## Local-ancestry (Tractor) model, 3-way admixed: 1-df tests, O/E normal / SPA (retrospective or fastSPA) [/ SPACox, total dose of survival]\n\n")
    t <- do.call(rbind, lapply(ft, function(f) { r <- read_tr(f); o <- r$one
        do.call(rbind, lapply(split(o, o$test), function(d) { e <- all(is.na(d$p_emp))
            f3 <- function(a) paste(c(oe(d$p_normal, a), oe(d$p_spa, a), if (!e) oe(d$p_emp, a)), collapse = " / ")
            data.frame(trait = r$trait, n = r$n, events = r$events, base_MAF = r$maf, test = paste0("P_", d$test[1]), tests = nrow(d),
                       `1e-3` = f3(1e-3), `1e-4` = f3(1e-4), `1e-5` = f3(1e-5), check.names = FALSE) })) }))
    md(t)
    cat("### P_JOINT (two or more dose terms): score / reported (score, refit below 1e-4) / ACAT; refit counts\n\n")
    t <- do.call(rbind, lapply(ft, function(f) { r <- readRDS(f); j <- r$joint[r$joint$df >= 2, ]
        data.frame(trait = r$trait, n = r$n, events = r$events, base_MAF = r$maf, variants = nrow(j),
                   `1e-3` = paste(oe(j$p_score, 1e-3), oe(j$p_reported, 1e-3), oe(j$p_acat, 1e-3), sep = " / "),
                   `1e-4` = paste(oe(j$p_score, 1e-4), oe(j$p_reported, 1e-4), oe(j$p_acat, 1e-4), sep = " / "),
                   `1e-5` = paste(oe(j$p_score, 1e-5), oe(j$p_reported, 1e-5), oe(j$p_acat, 1e-5), sep = " / "),
                   `1e-4 if the refit were ML-first / Firth-always` = { scr <- !is.na(j$p_ml)
                       paste(oe(ifelse(scr, j$p_ml, j$p_score), 1e-4), oe(ifelse(scr, j$p_firth, j$p_score), 1e-4), sep = " / ") },
                   refits = sum(grepl("lrt", j$method)), firth = sum(grepl("firth", j$method)),
                   `screened: ML / Firth p < 1e-4` = sprintf("%d / %d of %d", sum(j$p_ml < 1e-4, na.rm = TRUE), sum(j$p_firth < 1e-4, na.rm = TRUE), sum(!is.na(j$p_ml))), check.names = FALSE) }))
    md(t)
    cat("### The refit's own calibration (unscreened random variants): O/E score / ML LRT / Firth LRT\n\n")
    t <- do.call(rbind, lapply(ft, function(f) { r <- readRDS(f); a <- r$allrefit; if (is.null(a)) return(NULL)
        data.frame(trait = r$trait, n = r$n, events = r$events, base_MAF = r$maf, variants = nrow(a),
                   `1e-2` = paste(oe(a$p_score, 1e-2), oe(a$p_ml, 1e-2), oe(a$p_firth, 1e-2), sep = " / "),
                   `5e-2` = paste(oe(a$p_score, 5e-2), oe(a$p_ml, 5e-2), oe(a$p_firth, 5e-2), sep = " / "), check.names = FALSE) }))
    if (!is.null(t)) md(t)
    allt <- do.call(rbind, lapply(ft, function(f) { r <- read_tr(f); cbind(r$one, trait = r$trait, exp_ev = r$one$mac * r$events / r$n) }))
    allt$mac_bin <- cut(allt$mac, c(0, 9, 19, 49, Inf), c("5-9", "10-19", "20-49", "50+"))
    allt$ev_bin <- exp_bins(allt$exp_ev)
    cat("Local-ancestry 1-df tests, pooled by MAC (O/E 1e-3 / 1e-4, normal | SPA):\n\n")
    md(do.call(rbind, lapply(split(allt, list(allt$trait, allt$mac_bin), drop = TRUE), function(d) data.frame(trait = d$trait[1], MAC = d$mac_bin[1], tests = nrow(d),
        normal = paste(oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), sep = " / "), SPA = paste(oe(d$p_spa, 1e-3), oe(d$p_spa, 1e-4), sep = " / ")))))
    cat("... and by expected events / cases among carriers (MAC x D / N):\n\n")
    md(do.call(rbind, lapply(split(allt, list(allt$trait, allt$ev_bin), drop = TRUE), function(d) data.frame(trait = d$trait[1], expected_events = d$ev_bin[1], tests = nrow(d),
        normal = paste(oe(d$p_normal, 1e-3), oe(d$p_normal, 1e-4), sep = " / "), SPA = paste(oe(d$p_spa, 1e-3), oe(d$p_spa, 1e-4), sep = " / ")))))
}
if (file.exists(file.path(dir, "power.rds"))) { cat("## Power sanity (n = 1000, alternative)\n\n"); p <- readRDS(file.path(dir, "power.rds")); p[] <- lapply(p, function(x) if (is.numeric(x)) signif(x, 3) else x); md(p) }
# --- candidate validity floors: O/E (1e-3 / 1e-4) of the CORRECTED p among the tests a rule flags TESTABLE = 1 and = 0
floors <- expand.grid(mac = c(5, 10, 20), exp_ev = c(0, 1, 2, 5))
floor_table <- function(d, pcol, label) {
    cat("### Candidate floors,", label, "(", pcol, "): O/E 1e-3 / 1e-4 among TESTABLE = 1 | = 0; share flagged 0\n\n")
    md(do.call(rbind, lapply(seq_len(nrow(floors)), function(k) { f <- floors[k, ]; ok <- d$mac >= f$mac & d$exp_ev >= f$exp_ev
        data.frame(rule = sprintf("MAC >= %d, E[events | carriers] >= %g", f$mac, f$exp_ev),
                   testable = paste(oe(d[[pcol]][ok], 1e-3), oe(d[[pcol]][ok], 1e-4), sep = " / "),
                   not_testable = if (any(!ok)) paste(oe(d[[pcol]][!ok], 1e-3), oe(d[[pcol]][!ok], 1e-4), sep = " / ") else "-",
                   share_0 = sprintf("%.2f", mean(!ok))) })))
}
if (length(fs)) floor_table(all, "p_retro", "Cox standard, retrospective SPA")
if (length(fb)) floor_table(allb, "p_spa", "binary standard, fastSPA")
if (length(ft)) for (tr in unique(allt$trait)) floor_table(allt[allt$trait == tr, ], "p_spa", paste("local-ancestry 1-df tests,", tr))
