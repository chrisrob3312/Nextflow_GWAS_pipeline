#!/usr/bin/env Rscript

# ============================================================================
# Meta-analyse Tractor-GENESIS results across ancestry strata -> POOLED
# ============================================================================
# Combines per-stratum summary statistics (EUR, AAC, LAT1, LAT2, EAS, SAS,
# OTHER) into one pooled result per variant using inverse-variance (IVW) meta-analysis:
# --method fixed (what STEP 2 runs since 30 Nov 2026; computed on whole columns, seconds per
# million variants) or --method random (metafor REML per variant, ~30 ms each: ~80 h genome-wide,
# kept for small sets and checks). The file is descriptive; MR-MEGA is the cross-ancestry test.
#
# Tractor-GENESIS output has one BETA/SE per ancestry background per stratum
# (BETA_EUR, BETA_AFR, BETA_AMR ...). The same background is meta-analysed
# ACROSS strata (e.g. the AMR-background effect in LAT1 + LAT2 + OTHER), so
# the pooled file keeps the Tractor structure and stays comparable with the
# per-stratum files. BETA_TOTAL (the total-dose effect) is pooled the same way, and the output is
# sorted on its pooled P_TOTAL; P_JOINT is the strata's P_JOINT combined with Fisher's method, a
# descriptive summary. A variant (or a background) in fewer than two strata is not pooled: NA,
# never one stratum's estimate presented as pooled. METHOD says how each row was pooled.
#
# Usage:
#   meta_analyze_strata.R --input_dir results/gwas/OS --strata EUR,AAC,LAT1,LAT2,OTHER \
#                         --output results/gwas/os/POOLED.ivw_descriptive.sumstats.gz
# The output starts with "##" lines: strata= (pooled), strata_skipped= (below MIN_STRATUM_N, from
# --strata_skipped), backgrounds= (the ancestry backgrounds pooled), method=, sorted_on=, covariates=,
# heterozygosity= (the outliers left out or kept, QC-3), sample_exclusion= (the owner's EXCLUDE_SAMPLES list, 2 Dec
# 2026; per stratum, as each counts its own), and, for a survival trait (and a binary one, since 2 Dec 2026),
# relatedness= (how each stratum handled relatives: its model and why), study_term= and study_groups= (its study term and study groups, 1 Dec 2026);
# each once when the strata agree, per stratum (<key>_<stratum>=) when they differ.
# ============================================================================

suppressPackageStartupMessages({ library(data.table); library(optparse) })
local({   # sumstats_meta / fwrite_sumstats ("## key=value" lines), from next to this script
    f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
    source(file.path(if (length(f) > 0) dirname(normalizePath(f[1])) else "bin", "sumstats_io.R"))
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--input_dir", type = "character"),
    make_option("--strata", type = "character", default = "EUR,AAC,LAT1,LAT2,EAS,SAS,OTHER"),
    make_option("--pattern", type = "character", default = "{stratum}.sumstats.gz",
                help = "File name pattern inside input_dir [default: {stratum}.sumstats.gz]"),
    make_option("--method", type = "character", default = "random", help = "random or fixed"),
    make_option("--min_strata", type = "integer", default = 2),
    make_option("--strata_skipped", type = "character", default = "",
                help = "Strata left out because they were skipped (below MIN_STRATUM_N); recorded in the header only"),
    make_option("--output", type = "character", default = "POOLED.ivw_descriptive.sumstats.gz"),
    make_option("--threads", type = "integer", default = 4),
    make_option("--se_source", type = "character", default = "auto",
                help = paste("The SE each stratum is weighted by: auto (SE_P_* when every stratum has them, else the model SE),",
                             "p (SE_P_*, required in every stratum) or model (SE_TOTAL / SE_<anc> whatever the tables carry:",
                             "METAL's STDERR scheme, the common-practice route of the 2 x 2 comparison, 10 Dec 2026) [default: auto]"))
)))

setDTthreads(opt$threads)
if (!opt$method %in% c("random", "fixed")) stop("--method must be random or fixed")
if (!opt$se_source %in% c("auto", "p", "model")) stop("--se_source must be auto, p or model")
has_metafor <- requireNamespace("metafor", quietly = TRUE)
strata <- strsplit(opt$strata, ",")[[1]]
method_label <- if (opt$method == "fixed") "IVW fixed effect" else if (has_metafor) "random effects (metafor REML)" else
    "IVW fixed effect (metafor not installed; --method random asked for)"

cat("Meta-analysing strata:", paste(strata, collapse = ", "), "\n")
cat("Method:", method_label, "\n\n")

# Load strata. Each table carries its STRATUM column (the adapter's first column); it must name
# the stratum the file is pooled as.
dt_list <- list(); cov_by_stratum <- c(); rel_by_stratum <- c(); st_by_stratum <- c(); sg_by_stratum <- c(); het_by_stratum <- c()
model_by_stratum <- c(); has_se_p <- c(); untested_by_stratum <- c()
excl_by_stratum <- c()     # the owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026), as each stratum's table says
for (s in strata) {
    f <- file.path(opt$input_dir, gsub("\\{stratum\\}", s, opt$pattern))
    if (!file.exists(f)) { cat("  ", s, ": missing (", f, ")\n"); next }
    m_s <- sumstats_meta(f)
    cov_by_stratum[s] <- sumstats_meta_value(m_s, "covariates")
    rel_by_stratum[s] <- sumstats_meta_value(m_s, "relatedness")      # survival tables (decision GW-11); binary tables (BINARY_RELATEDNESS, 2 Dec 2026)
    st_by_stratum[s] <- sumstats_meta_value(m_s, "study_term")       # survival tables (the study term, 1 Dec 2026)
    sg_by_stratum[s] <- sumstats_meta_value(m_s, "study_groups")
    het_by_stratum[s] <- sumstats_meta_value(m_s, "heterozygosity")   # every table (QC-3, 1 Dec 2026)
    excl_by_stratum[s] <- sumstats_meta_value(m_s, "sample_exclusion") # every table (2 Dec 2026)
    model_by_stratum[s] <- sumstats_meta_value(m_s, "model")          # survival / binary / quantitative (the validity floor)
    untested_by_stratum[s] <- sumstats_p_joint_not_tested(m_s)        # SURVIVAL_RELATEDNESS=spagrm: its P_JOINT not tested (2 Dec 2026)
    d <- fread(f)
    has_se_p[s] <- "SE_P_TOTAL" %in% names(d)
    if ("STRATUM" %in% names(d)) {
        other <- setdiff(unique(as.character(d$STRATUM)), s)
        if (length(other)) stop(f, " is pooled as stratum ", s, " but its STRATUM column says ", paste(other, collapse = ", "))
    } else {
        d[, STRATUM := s]
    }
    dt_list[[s]] <- d
    cat("  ", s, ":", nrow(d), "variants\n")
}
if (length(dt_list) < opt$min_strata) stop("Fewer than ", opt$min_strata, " strata found")
all <- rbindlist(dt_list, fill = TRUE)

# Ancestry backgrounds from the BETA_<anc> columns (BETA_TOTAL is the total-dose effect, not one)
bg <- setdiff(sub("^BETA_", "", grep("^BETA_[A-Za-z0-9]+$", names(all), value = TRUE)), "TOTAL")   # not BETA_<anc>_EXACT (10 Dec 2026)
has_total <- all(c("BETA_TOTAL", "SE_TOTAL") %in% names(all))
# The SE each stratum is weighted by (decision SP-4, 1 Dec 2026): SE_P_TOTAL / SE_P_<anc>, the SE that agrees with the
# stratum's reported (corrected) p, |BETA| / qnorm(1 - P/2); the saddlepoint changes P, not BETA / SE, so an IVW of the
# model SE would ignore it. Every stratum must carry them, or the model SE is used for all and the header says so.
use_se_p <- length(has_se_p) > 0 && all(has_se_p) && opt$se_source != "model"
if (opt$se_source == "p" && !all(has_se_p)) stop("--se_source p: no SE_P_TOTAL column in ", paste(names(has_se_p)[!has_se_p], collapse = ", "))
se_name <- function(b) if (use_se_p) paste0("SE_P_", b) else paste0("SE_", b)
if (!use_se_p && any(has_se_p) && opt$se_source != "model") cat("NOTE: not every stratum has SE_P_* columns (", paste(names(has_se_p)[!has_se_p], collapse = ", "),
                                    "): the model SE is used for all\n")
has_joint <- "P_JOINT" %in% names(all)      # FALSE for --assoc_model standard tables (the total dose only)
if (!has_joint) all[, P_JOINT := NA_real_]
cat("\nAncestry backgrounds:", paste(bg, collapse = ", "), "\n")
if (!has_total) cat("NOTE: no BETA_TOTAL / SE_TOTAL (tables from before CP-19): sorted on the Fisher P_JOINT instead\n")

# pool(b, se): estimate over the strata with an estimate. Fewer than two contributing strata: NA,
# never one stratum's estimate presented as pooled (CP-23). Records the method actually used.
pool <- function(b, se) {
    ok <- !is.na(b) & !is.na(se) & se > 0
    k <- sum(ok)
    if (k < 2) return(list(beta = NA_real_, se = NA_real_, p = NA_real_, i2 = NA_real_, n = k, method = NA_character_))
    if (opt$method == "random" && has_metafor) {
        m <- tryCatch(metafor::rma(yi = b[ok], sei = se[ok], method = "REML"), error = function(e) NULL)
        if (!is.null(m)) return(list(beta = as.numeric(m$beta), se = m$se, p = m$pval, i2 = m$I2, n = k, method = "REML"))
    }
    w <- 1 / se[ok]^2; bm <- sum(w * b[ok]) / sum(w); sem <- sqrt(1 / sum(w))
    Q <- sum(w * (b[ok] - bm)^2); df <- k - 1
    list(beta = bm, se = sem, p = 2 * pnorm(-abs(bm / sem)), i2 = if (Q > 0) max(0, (Q - df) / Q * 100) else 0, n = k,
         method = if (opt$method == "random" && has_metafor) "IVW (REML failed)" else "IVW")
}

fisher_p <- function(p) {
    p <- p[!is.na(p) & p > 0]
    if (length(p) == 0) return(NA_real_)
    pchisq(-2 * sum(log(p)), df = 2 * length(p), lower.tail = FALSE)
}

# Fixed effect on whole columns (30 Nov 2026): the same arithmetic as pool() and fisher_p(), done
# once per column instead of once per variant. The per-variant loop below took ~10 s per 20,000
# variants (about 1.5 h genome-wide); this takes seconds. tests/test_chassis.sh checks the two equal.
pool_fixed_columns <- function(all, bg, has_total, strata_order) {
    ids <- all[, .(CHR = CHR[1L], POS = POS[1L], REF = REF[1L], ALT = ALT[1L], N = sum(N, na.rm = TRUE), N_STRATA = .N), by = ID]
    ids[, N := as.numeric(N)]
    strata_str <- rep("", nrow(ids))
    for (s in strata_order) {
        has <- ids$ID %chin% all$ID[all$STRATUM == s]
        strata_str <- ifelse(has, ifelse(nzchar(strata_str), paste0(strata_str, ";", s), s), strata_str)
    }
    ids[, STRATA := strata_str]
    pool_cols <- function(bcol, scol) {          # columns of pool(): beta, se, p, i2, n, method
        x <- data.table(ID = all$ID, b = all[[bcol]], s = all[[scol]])
        x[, ok := !is.na(b) & !is.na(s) & s > 0]
        x[, w := fifelse(ok, 1 / s^2, 0)]
        x[, wb := fifelse(ok, w * b, 0)]
        x[, oki := as.integer(ok)]
        a <- x[, .(k = sum(oki), sw = sum(w), swb = sum(wb)), by = ID]
        a[, bm := swb / sw]
        x[a, bm := i.bm, on = "ID"]
        x[, wq := fifelse(ok, w * (b - bm)^2, 0)]
        a[x[, .(Q = sum(wq)), by = ID], Q := i.Q, on = "ID"]
        a <- a[match(ids$ID, a$ID)]
        k <- a$k; pooled_ok <- k >= 2
        beta <- fifelse(pooled_ok, a$bm, NA_real_); se <- fifelse(pooled_ok, sqrt(1 / a$sw), NA_real_)
        df <- k - 1; Q <- a$Q
        list(beta = beta, se = se, p = fifelse(pooled_ok, 2 * pnorm(-abs(beta / se)), NA_real_),
             i2 = fifelse(pooled_ok, fifelse(Q > 0, pmax(0, (Q - df) / Q * 100), 0), NA_real_),
             n = k, method = fifelse(pooled_ok, "IVW", NA_character_), contrib = a$k)
    }
    # the validity flag of a pooled estimate (SP-3, 1 Dec 2026): 1 when every stratum estimate in it is testable, else 0;
    # NA when nothing was pooled or the inputs carry no flag
    flag_cols <- function(bcol, scol, fcol, pooled_beta) {
        if (!fcol %in% names(all)) return(rep(NA_integer_, nrow(ids)))
        x <- data.table(ID = all$ID, ok = !is.na(all[[bcol]]) & !is.na(all[[scol]]) & all[[scol]] > 0, f = all[[fcol]])
        a <- x[ok == TRUE, .(fl = as.integer(all(!is.na(f) & f == 1L))), by = ID]
        fl <- a$fl[match(ids$ID, a$ID)]
        fifelse(is.na(pooled_beta), NA_integer_, fl)
    }
    out <- copy(ids)
    if (has_total) {
        m <- pool_cols("BETA_TOTAL", se_name("TOTAL"))
        out[, `:=`(BETA_TOTAL = m$beta, SE_TOTAL = m$se, P_TOTAL = m$p, I2_STRATA_TOTAL = m$i2, N_STRATA_TOTAL = m$n, METHOD = m$method)]
        out[, TESTABLE_TOTAL := flag_cols("BETA_TOTAL", se_name("TOTAL"), "TESTABLE_TOTAL", m$beta)]
    } else out[, METHOD := NA_character_]
    lp <- data.table(ID = all$ID, l = fifelse(!is.na(all$P_JOINT) & all$P_JOINT > 0, log(all$P_JOINT), 0),
                     v = as.integer(!is.na(all$P_JOINT) & all$P_JOINT > 0))
    f <- lp[, .(S = sum(l), c = sum(v)), by = ID][match(ids$ID, ID)]
    out[, P_JOINT := fifelse(N_STRATA >= 2 & f$c > 0, pchisq(-2 * f$S, df = 2 * f$c, lower.tail = FALSE), NA_real_)]
    for (a in bg) {
        bcol <- paste0("BETA_", a); scol <- se_name(a); mac_col <- paste0("MAC_", a)
        m <- pool_cols(bcol, scol)
        if (mac_col %in% names(all)) {
            contributing <- !is.na(all[[bcol]]) & !is.na(all[[scol]]) & all[[scol]] > 0
            mc <- data.table(ID = all$ID, v = fifelse(contributing & !is.na(all[[mac_col]]), as.numeric(all[[mac_col]]), 0))[
                , .(S = sum(v)), by = ID][match(ids$ID, ID)]
            out[, (mac_col) := fifelse(m$contrib > 0, mc$S, NA_real_)]
        } else out[, (mac_col) := NA_real_]
        out[, (bcol) := m$beta]
        out[, (paste0("SE_", a)) := m$se]          # the pooled SE (from the SE_P weights when used)
        out[, (paste0("Z_", a)) := fifelse(!is.na(m$se) & m$se > 0, m$beta / m$se, NA_real_)]
        out[, (paste0("P_", a)) := m$p]
        out[, (paste0("I2_STRATA_", a)) := m$i2]
        out[, (paste0("N_STRATA_", a)) := m$n]
        out[, (paste0("TESTABLE_", a)) := flag_cols(bcol, scol, paste0("TESTABLE_", a), m$beta)]
    }
    out
}

cat("Running meta-analysis on", length(unique(all$ID)), "variants...\n")
has_flag <- vapply(c(TOTAL = "TOTAL", setNames(bg, bg)), function(b) paste0("TESTABLE_", b) %in% names(all), NA)
pooled <- if (opt$method == "fixed") pool_fixed_columns(all, bg, has_total, names(dt_list)) else all[, {
    out <- list(CHR = CHR[1], POS = POS[1], REF = REF[1], ALT = ALT[1],
                N = as.numeric(sum(N, na.rm = TRUE)), N_STRATA = .N, STRATA = paste(STRATUM, collapse = ";"))
    if (has_total) {
        s_tot <- get(se_name("TOTAL"))
        m <- pool(BETA_TOTAL, s_tot)
        out$BETA_TOTAL <- m$beta; out$SE_TOTAL <- m$se; out$P_TOTAL <- m$p
        out$I2_STRATA_TOTAL <- m$i2; out$N_STRATA_TOTAL <- m$n
        out$METHOD <- m$method
        ctb <- !is.na(BETA_TOTAL) & !is.na(s_tot) & s_tot > 0
        out$TESTABLE_TOTAL <- if (!has_flag[["TOTAL"]] || is.na(m$beta)) NA_integer_ else { ft <- get("TESTABLE_TOTAL"); as.integer(all(!is.na(ft[ctb]) & ft[ctb] == 1L)) }
    } else out$METHOD <- NA_character_
    # Fisher's combination: descriptive; none from --assoc_model standard tables (no P_JOINT column)
    out$P_JOINT <- if (.N >= 2 && has_joint) fisher_p(P_JOINT) else NA_real_
    for (a in bg) {
        b <- get(paste0("BETA_", a)); s <- get(se_name(a))
        m <- pool(b, s)
        contributing <- !is.na(b) & !is.na(s) & s > 0
        mac_col <- paste0("MAC_", a)
        # MAC over the strata that contribute to this background's pooled estimate only
        out[[mac_col]]  <- if (mac_col %in% names(.SD) && any(contributing)) as.numeric(sum(get(mac_col)[contributing], na.rm = TRUE)) else NA_real_
        out[[paste0("BETA_", a)]] <- m$beta
        out[[paste0("SE_", a)]]   <- m$se
        out[[paste0("Z_", a)]]    <- if (!is.na(m$se) && m$se > 0) m$beta / m$se else NA_real_
        out[[paste0("P_", a)]]    <- m$p
        out[[paste0("I2_STRATA_", a)]] <- m$i2
        out[[paste0("N_STRATA_", a)]]  <- m$n
        fl <- paste0("TESTABLE_", a)
        out[[fl]] <- if (!has_flag[[a]] || is.na(m$beta)) NA_integer_ else { fa <- get(fl); as.integer(all(!is.na(fa[contributing]) & fa[contributing] == 1L)) }
    }
    out
}, by = ID]

# Heterogeneity across ancestry BACKGROUNDS of the pooled estimates: a naive Cochran's Q that
# ignores the covariance between backgrounds (the adapter's Q_HET / P_HET / I2 use it), hence the
# _NAIVE names, so the two never share a column name (CP-23). None from --assoc_model standard tables
# (no background columns). On whole columns (30 Nov 2026; it was a per-variant loop): the same arithmetic,
# backgrounds in order.
if (length(bg) >= 1) local({
    n <- nrow(pooled); sw <- swb <- numeric(n); k <- integer(n)
    B <- lapply(bg, function(a) pooled[[paste0("BETA_", a)]]); S <- lapply(bg, function(a) pooled[[paste0("SE_", a)]])
    OK <- lapply(seq_along(bg), function(j) !is.na(B[[j]]) & !is.na(S[[j]]) & S[[j]] > 0)
    W <- lapply(seq_along(bg), function(j) fifelse(OK[[j]], 1 / S[[j]]^2, 0))
    for (j in seq_along(bg)) { sw <- sw + W[[j]]; swb <- swb + fifelse(OK[[j]], W[[j]] * B[[j]], 0); k <- k + OK[[j]] }
    bm <- swb / sw; Q <- numeric(n)
    for (j in seq_along(bg)) Q <- Q + fifelse(OK[[j]], W[[j]] * (B[[j]] - bm)^2, 0)
    het <- k >= 2; df <- k - 1
    pooled[, `:=`(Q_HET_NAIVE = fifelse(het, Q, NA_real_), DF_HET_NAIVE = fifelse(het, as.numeric(df), NA_real_),
                  P_HET_NAIVE = fifelse(het, pchisq(Q, df, lower.tail = FALSE), NA_real_),
                  I2_NAIVE = fifelse(het, fifelse(Q > 0, pmax(0, (Q - df) / Q * 100), 0), NA_real_))]
})

# Sorted, and tallied, on the pooled P (the total-dose effect pooled across strata), not on the
# Fisher P_JOINT
sort_col <- if (has_total) "P_TOTAL" else "P_JOINT"
setorderv(pooled, sort_col, na.last = TRUE)
# The strata's "## covariates=" lines (CP-08), "## relatedness=" (a survival or binary trait's handling of relatives,
# decision GW-11; binary traits 2 Dec 2026) and "## study_term=" / "## study_groups=" (its study term and study groups, 1 Dec 2026; the groups
# differ by stratum): one line when the strata agree, one per stratum otherwise, none when no stratum has it
carry_meta <- function(by_stratum, key) {
    known <- by_stratum[!is.na(by_stratum)]
    if (length(known) == 0) return(character())
    if (length(unique(known)) == 1 && length(known) == length(by_stratum)) return(setNames(unname(known[1]), key))
    setNames(ifelse(is.na(by_stratum), "unknown", by_stratum), paste0(key, "_", names(by_stratum)))
}
meta <- c(carry_meta(model_by_stratum, "model"), carry_meta(cov_by_stratum, "covariates"), carry_meta(het_by_stratum, "heterozygosity"), carry_meta(rel_by_stratum, "relatedness"),
          carry_meta(st_by_stratum, "study_term"), carry_meta(sg_by_stratum, "study_groups"))
meta <- c(meta, carry_meta(excl_by_stratum, "sample_exclusion"))   # per stratum: how many of the list each analysed
# Scope (CP-22) and method (CP-23)
meta <- c(strata = paste(names(dt_list), collapse = ","),
          strata_skipped = if (nzchar(opt$strata_skipped)) opt$strata_skipped else "none",
          backgrounds = paste(bg, collapse = ","),
          method = paste0(method_label, "; a variant or background in fewer than two strata is not pooled (NA)"),
          sorted_on = paste0(sort_col, if (has_total) " (pooled total-dose effect)" else " (Fisher; no BETA_TOTAL in the inputs)"),
          P_JOINT = paste0("Fisher's combination of the strata's P_JOINT (descriptive)", if (any(untested_by_stratum))
              paste0("; not tested in ", paste(names(untested_by_stratum)[untested_by_stratum], collapse = ","), " (SURVIVAL_RELATEDNESS=spagrm: the Tractor terms are NA there)") else ""),
          se_source = if (use_se_p) paste("SE_P_TOTAL / SE_P_<anc>: each stratum is weighted by the SE that agrees with its reported (corrected) p,",
                                          "|BETA| / qnorm(1 - P/2) (decision SP-4, 1 Dec 2026; docs/SUMSTATS_SCHEMA.md); the pooled SE_TOTAL / SE_<anc> and",
                                          "P_TOTAL / P_<anc> follow from them") else
              if (opt$se_source == "model") paste("SE_TOTAL / SE_<anc>: the model SE (--se_source model: METAL's STDERR scheme, the common-practice",
                                                  "route; a saddlepoint-corrected stratum p does not reach the pooled P)") else
              "SE_TOTAL / SE_<anc>: the model SE (an input table has no SE_P_* columns: written before 1 Dec 2026)",
          validity_floor = "TESTABLE_TOTAL / TESTABLE_<anc> = 1 when every stratum estimate pooled into it is testable (its TESTABLE flag 1), else 0; NA when not pooled",
          meta)
fwrite_sumstats(pooled, opt$output, meta)
cat("\nPooled results:", opt$output, "\n")
cat("  Variants:", nrow(pooled), "| pooled (in two or more strata):", sum(pooled$N_STRATA >= 2), "\n")
cat(sprintf("  %s < 5e-8: %d | < 1e-5: %d\n", sort_col, sum(pooled[[sort_col]] < 5e-8, na.rm = TRUE), sum(pooled[[sort_col]] < 1e-5, na.rm = TRUE)))
