# ============================================================================
# simstudy/report/report_lib.R: summaries of the simulation study (INTERFACES.md section 4)
# ============================================================================
# Sourced by summarise.R, plots.R and report.R (after lib/ss_lib.R). Nothing here fits a model.
#
# How the summaries stay small in memory:
#   - a result table is read in chunks of --chunk_rows lines and reduced AT ONCE to counts that add up:
#       counts of tests and rejections per replicate (so that an interval can respect that the variants of one
#       replicate share one outcome), a histogram of -log10 p in bins of RP_BIN_W (quantiles, QQ plots and the critical
#       value of "power at matched type I error" are read from it), sums for the effect estimates, counts per rule band,
#       and paired differences from the base version of the same engine pooling.
#   - blocks are added up to a cell (summary/cells/<cell_id>/), cells are appended to the study tables one at a time.
#   - the whole study's result rows are never in memory together.
#
# Tables written to <run>/summary/ (the eight of the contract, columns exactly as SS_SUMMARY_SPECS, plus these):
#   calibration.tsv    type1.tsv + the replicate-aware interval, its design effect, and a flag (inside / above / below / unresolved)
#   power_matched.tsv  power at the method's OWN empirical critical value (the alpha-quantile of its null p-values in
#                      the same cell): an inflated method cannot win here
#   paired.tsv         difference in -log10 p from the base version of the same pooling, same variants and replicates
#   cutoff.tsv         the two bands either side of each automatic rule's cutoff, observed over expected, and "both forms"
#   hist.tsv.gz        the -log10 p histograms (QQ plots)
#   pooled_type1.tsv   false positives pooled over the cells of one trait x mode x relatives step (pass rule 1)
#   reduction.tsv      clean-control checks: a feature must change nothing where it is not needed
#   fault.tsv          planted-fault checks: the uncorrected or naive version must fail
#   cutoff_check.tsv   pass rule 3 per rule and method
#   scoreboard.tsv     method x block (stepped factor) x trait: pass / fail / not applicable / not installed
#   choice.tsv         the engine versions ranked as pass rule 5 says (the owner decides; nothing is chosen here)
#   verdict.tsv        every pass rule applied, one row per method x trait x mode x analysis x test x rule
#   memory.tsv         peak memory per stage and method group, when the chain's task records carry it
#   notes.tsv          what could not be read, and why
#   effect_truth.tsv   per block: which truth column effect.tsv and rule 4 were read against (beta_marginal when the
#                      dataset has it, else beta) and how many truth rows fell back to beta
#   direction.tsv      sign-error rate and directional power (Cao 2024): causal tests with a nonzero planted effect and
#                      an estimate; dir_power = right-signed rejections / tests, sign_error = wrong-signed / rejections
#   power_pattern.tsv  power by planted effect pattern (shared, graded, focal, opposite) and scope: 'variant' tests, and
#                      per-background tests where the background carries an effect or not (Gablenz 2026)
#   claims.tsv         the hierarchical claim "variant (level 1: joint or Cauchy test at alpha), then background k (level 2:
#                      anc<k> p <= claims.level2_alpha / K)": claims, false claims (background without a planted effect,
#                      or a null variant), right claims with the wrong sign; false_claim_rate = level-2 false-claim rate
#                      (Yekutieli 2008)
#   summary_info.tsv   the rules file used (md5, whether it is older than the first result), counts
# ============================================================================

RP_DIR <- file.path(SS_ROOT, "report")
RP_BIN_W <- 0.005                         # bin width of the -log10 p histogram
RP_BIN_MAX <- 6000L                       # last bin: -log10 p >= 30
RP_KEYS <- SS_SUMMARY_KEYS[-1]            # method_id trait mode analysis stratum test
RP_READ_COLS <- c("rep", "method_id", "trait", "mode", "analysis", "stratum", "variant_id", "test", "beta", "se", "p", "p_base",
                  "mac_events", "rule_spa", "rule_firth", "rule_refit", "status")
# the engine's default cutoffs (INTERFACES.md 3.3); a sweep id <id>#<tag> takes its own from lib/sweeps.tsv
RP_CUT_DEFAULT <- c(spa_cutoff = 2, firth_events = 10, refit_p = 1e-4)
RP_RULE_ARG <- c(rule_spa = "spa_cutoff", rule_firth = "firth_events", rule_refit = "refit_p")
RP_DIFF_EDGES <- c(0.001, 0.01, 0.1)      # paired.tsv: share of |difference in -log10 p| at or below each
RP_BF_EDGES <- c(0.01, 0.05, 0.1, 0.3)
RP_EXTRA_SPECS <- list(
    calibration = c(SS_SUMMARY_KEYS, "alpha", "n_tests", "n_reject", "rate", "ratio", "ci_lo", "ci_hi", "n_clusters", "design_effect",
                    "ci_lo_rep", "ci_hi_rep", "resolvable", "flag", "flag_rep", "sx2", "sxn", "sn2"),
    power_matched = c(SS_SUMMARY_KEYS, "alpha", "n_null", "crit_p", "n_tests", "n_reject", "power", "ci_lo", "ci_hi"),
    paired = c(SS_SUMMARY_KEYS, "ref_method_id", "set", "n_pairs", "mean_diff", "mean_abs_diff", "share_le_0.001", "share_le_0.01", "share_le_0.1", "max_abs_diff"),
    cutoff = c(SS_SUMMARY_KEYS, "rule", "cutoff", "n_all", "obs_below", "exp_below", "obs_above", "exp_above", "n_both_forms",
               paste0("bf_le_", RP_BF_EDGES)),
    hist = c(SS_SUMMARY_KEYS, "set", "bin", "n"),
    notes = c("cell_id", "block", "file", "problem"),
    effect_truth = c("cell_id", "block", "truth_column", "n_truth_rows", "n_fallback_beta"),
    direction = c(SS_SUMMARY_KEYS, "alpha", "n_tests", "n_reject", "n_right_sign", "n_wrong_sign", "power", "dir_power", "dir_power_lo", "dir_power_hi", "sign_error", "sign_error_lo", "sign_error_hi"),
    power_pattern = c(SS_SUMMARY_KEYS, "pattern", "scope", "alpha", "n_tests", "n_reject", "power", "ci_lo", "ci_hi"),
    claims = c(SS_SUMMARY_KEYS, "set", "alpha", "level2_alpha", "n_parent", "n_level1", "n_claims", "n_false_claims", "n_sign_wrong", "false_claim_rate"))

# optional keys of pass_rules.tsv and their defaults (the file in this folder sets them explicitly)
RP_RULE_DEFAULTS <- list(type1.fail_min_expected = 20, claims.level2_alpha = 0.05, readout.alpha = 5e-8)

# --- rules file, controls file ------------------------------------------------------------------------------------------
# rp_read_rules(path): pass_rules.tsv (key, value, source, what) as a named list; numbers where they look like numbers.
rp_read_rules <- function(path = file.path(RP_DIR, "pass_rules.tsv")) {
    d <- ss_fread(path, colClasses = "character")
    if (!identical(names(d), c("key", "value", "source", "what")) || anyDuplicated(d$key)) ss_stop(path, ": columns must be key value source what, keys unique")
    need <- c("min_expected", "type1.alpha_main", "type1.inflated_lo_main", "type1.conservative_hi_main", "type1.alpha_tail", "type1.inflated_lo_tail",
              "type1.corner_lo", "type1.provisional", "type1.interval", "control.median_abs_dlog10p", "control.power_diff", "control.power_alpha",
              "control.power_min_tests", "cutoff.step_lo", "cutoff.step_hi", "cutoff.spa_halfwidth", "cutoff.firth_below", "cutoff.firth_above",
              "cutoff.refit_factor", "cutoff.both_forms_dlog10p", "effect.coverage_lo", "effect.coverage_hi", "effect.min_n", "choice.power_alpha",
              "choice.power_tie", "plot.alpha_power", "plot.alpha_type1")
    if (length(setdiff(need, d$key))) ss_stop(path, ": missing rule(s): ", paste(setdiff(need, d$key), collapse = ", "))
    out <- lapply(setNames(d$value, d$key), function(v) { n <- suppressWarnings(as.numeric(v)); if (is.na(n)) v else n })
    # keys added after the first runs: a rules file from an older code snapshot does not have them and gets these defaults
    for (k in names(RP_RULE_DEFAULTS)) if (is.null(out[[k]])) out[[k]] <- RP_RULE_DEFAULTS[[k]]
    if (!out$type1.interval %in% c("replicate", "binomial")) ss_stop(path, ": type1.interval must be replicate or binomial")
    if (!any(abs(out$readout.alpha - SS_ALPHAS) < 1e-12 * out$readout.alpha)) ss_stop(path, ": readout.alpha must be one of ", paste(SS_ALPHAS, collapse = ", "))
    if (!any(abs(out$control.median_abs_dlog10p - RP_DIFF_EDGES) < 1e-12)) ss_stop(path, ": control.median_abs_dlog10p must be one of ", paste(RP_DIFF_EDGES, collapse = ", "), " (the edges the summaries count at)")
    if (!any(abs(out$cutoff.both_forms_dlog10p - RP_BF_EDGES) < 1e-12)) ss_stop(path, ": cutoff.both_forms_dlog10p must be one of ", paste(RP_BF_EDGES, collapse = ", "))
    attr(out, "table") <- d; attr(out, "path") <- normalizePath(path); attr(out, "md5") <- unname(tools::md5sum(path))
    out
}
rp_read_controls <- function(path = file.path(RP_DIR, "controls.tsv")) {
    d <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character", na.strings = NULL)
    if (!identical(names(d), c("check_id", "kind", "feature", "method_regex", "traits", "cells", "what", "source"))) ss_stop(path, ": columns must be check_id kind feature method_regex traits cells what source")
    if (anyDuplicated(d$check_id) || !all(d$kind %in% c("reduction", "situation", "fault"))) ss_stop(path, ": check_id must be unique and kind one of reduction, situation, fault")
    d[]
}
# rp_select_cells(grid, "fam_share>=0.3;h2_bg>0|maf<=0.01"): cell ids. ';' = and, '|' = or, '*' = every cell.
# Operators = != >= <= > <; numbers compare as numbers, anything else as text.
rp_select_cells <- function(grid, selector) {
    if (is.null(grid) || !nrow(grid)) return(character(0))
    if (selector == "*") return(grid$cell_id)
    keep <- rep(FALSE, nrow(grid))
    for (alt in strsplit(selector, "|", fixed = TRUE)[[1]]) {
        ok <- rep(TRUE, nrow(grid))
        for (cond in strsplit(alt, ";", fixed = TRUE)[[1]]) {
            m <- regmatches(cond, regexec("^([A-Za-z_0-9]+)(>=|<=|!=|=|>|<)(.+)$", cond))[[1]]
            if (length(m) != 4) ss_stop("cell selector: cannot read '", cond, "' (want factor>=value, factor=value, ...)")
            if (!m[2] %in% names(grid)) ss_stop("cell selector: '", m[2], "' is not a grid factor")
            x <- grid[[m[2]]]; v <- suppressWarnings(as.numeric(m[4]))
            if (is.numeric(x) && !is.na(v)) { a <- x; b <- v; tol <- 1e-9 * max(1, abs(v)) } else { a <- as.character(x); b <- m[4]; tol <- 0
                if (m[3] %in% c(">=", "<=", ">", "<")) ss_stop("cell selector: '", cond, "' compares text with an order operator") }
            ok <- ok & switch(m[3], "=" = if (tol > 0) abs(a - b) <= tol else a == b, "!=" = if (tol > 0) abs(a - b) > tol else a != b,
                              ">=" = a >= b - tol, "<=" = a <= b + tol, ">" = a > b + tol, "<" = a < b - tol)
        }
        keep <- keep | ok
    }
    grid$cell_id[keep]
}
# the grid, or NULL (with a note) when the run has none: every summary still works, the checks that need factors say so
rp_grid <- function(run_dir) {
    f <- file.path(run_dir, "grid.tsv")
    if (!file.exists(f)) return(NULL)
    tryCatch(ss_read_grid(f), error = function(e) { ss_warn("grid.tsv could not be read (", conditionMessage(e), "): summaries proceed without factors"); NULL })
}
# block label of a cell on the scoreboard: the stepped factor, "centre", or the design
rp_cell_block <- function(grid) ifelse(grid$design == "centre", "centre", ifelse(grid$design == "oat", grid$stepped, paste0(grid$design, ": ", grid$stepped)))

# --- method ids ---------------------------------------------------------------------------------------------------------
# the base version an id is compared with: eng.la.melded -> eng.la.base, eng.mega.spa#c1 -> eng.mega.base,
# meta.fe@eng.strat.melded -> meta.fe@eng.strat.base; NA when the id has no engine part or is the base itself.
rp_reference_id <- function(id) {
    ref <- sub("eng\\.(strat|mega|la)\\.[A-Za-z0-9_+-]+(#[^@]*)?", "eng.\\1.base", id)
    ifelse(ref == id | !grepl("eng\\.(strat|mega|la)\\.", id), NA_character_, ref)
}
rp_is_reference <- function(id) grepl("eng\\.(strat|mega|la)\\.base$", id)
rp_is_sweep <- function(id) grepl("#", id, fixed = TRUE)
rp_tag <- function(id) ifelse(rp_is_sweep(id), sub("^[^#]*#([^@]*).*$", "\\1", id), NA_character_)
# feature-set word of an engine id (letters, digits, _ + -: the engine's rung ids may be more than one lower-case word)
rp_feature <- function(id) ifelse(grepl("eng\\.(strat|mega|la)\\.", id), sub("^.*eng\\.(strat|mega|la)\\.([A-Za-z0-9_+-]+).*$", "\\2", id), NA_character_)

# --- correction rungs (ladder figure) --------------------------------------------------------------------------------------
# Labels and order of the engine's feature sets: simstudy/lib/rungs.tsv when present, else the method-id words (order of
# SS_FEATURE_SETS; base, spa, spamix, spamixlocal, spagrm and melded are rungs, the rest add-ons). Two layouts are read:
#   - the engine's (INTERFACES.md 3.3): feature, rung, label, kind = rung | addon | test | control, present, what;
#     a rung number may hold several features (R5: gatevar, groupvar, firth), test and control rows are drawn as add-ons;
#   - the short one: feature_set, label, order, kind = rung | addon.
# Colours: a fixed colour-blind-safe palette (Okabe-Ito) indexed by rung NUMBER, so a rung keeps its colour in every
# figure and the features of one rung share it (told apart by symbol and a label that names the feature); add-ons are
# dashed and take the palette again (without black) in their own order.
RP_RUNG_PAL <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")
# add-on colours share none with the rungs (a dashed add-on must not read as a rung of the same colour)
RP_ADDON_PAL <- c("#7F7F7F", "#8C510A", "#01665E", "#762A83", "#B2182B", "#2166AC")
RP_RUNG_SHAPE <- c(16, 17, 15, 18, 4, 8, 7, 3, 9, 10, 12, 13)
RP_ADDON_SHAPE <- c(1, 2, 0, 5, 6, 14)
RP_RUNGS_DEFAULT <- file.path(SS_ROOT, "lib", "rungs.tsv")
rp_read_rungs <- function(path) {
    d <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character", na.strings = c("NA", ""))
    if (!"feature_set" %in% names(d) && "feature" %in% names(d)) data.table::setnames(d, "feature", "feature_set")
    if (!"order" %in% names(d) && "rung" %in% names(d)) d[, order := rung]
    if (!all(c("feature_set", "label", "order", "kind") %in% names(d))) ss_stop(path, ": columns must include feature_set (or feature) label order (or rung) kind")
    if (anyDuplicated(d$feature_set) || !all(d$kind %in% c("rung", "addon", "test", "control"))) ss_stop(path, ": feature_set must be unique, kind rung or addon (or test / control, drawn as add-ons)")
    d[, rung := suppressWarnings(as.numeric(order))]
    if (anyNA(d[kind == "rung"]$rung)) ss_stop(path, ": every kind rung row needs a number in order (or rung)")
    d[kind != "rung", rung := NA_real_]
    d[kind %in% c("test", "control"), kind := "addon"]
    # order: rungs by number then file row; add-ons after every rung, in file row order
    d[, order := ifelse(kind == "rung", rung + seq_len(.N) / 1e4, 1e3 + seq_len(.N))]
    # several features on one rung: the label names the feature, so the legend tells them apart
    d[kind == "rung", label := if (.N > 1L) paste0(label, " (", feature_set, ")") else label, by = rung]
    d[, .(feature_set, label, order, kind, rung)]
}
# rp_rung_table(features, rungs): one row per feature that ran, with label, kind, colour, linetype, shape, source.
# rungs = a rp_read_rungs() table or NULL (labels from the method ids). A feature that ran but is not in rungs.tsv is
# an add-on labelled by its id word.
rp_rung_table <- function(features, rungs = NULL) {
    features <- unique(features[!is.na(features)])
    fb <- data.table::data.table(feature_set = SS_FEATURE_SETS, label = SS_FEATURE_SETS, order = seq_along(SS_FEATURE_SETS),
                                 kind = ifelse(SS_FEATURE_SETS %in% c("base", "spa", "spamix", "spamixlocal", "spagrm", "melded"), "rung", "addon"), source = "method id")
    fb[, rung := ifelse(kind == "rung", order, NA_real_)]
    full <- if (is.null(rungs)) fb else data.table::copy(rungs)[, source := "rungs.tsv"]
    if (!"rung" %in% names(full)) full[, rung := ifelse(kind == "rung", order, NA_real_)]
    extra <- setdiff(features, full$feature_set)
    if (length(extra)) full <- rbind(full, data.table::data.table(feature_set = extra, label = extra, order = max(full$order) + seq_along(extra), kind = "addon",
                                                                 source = if (is.null(rungs)) "method id" else "method id (not in rungs.tsv)", rung = NA_real_), use.names = TRUE)
    full <- full[order(kind != "rung", order)]
    rl <- sort(unique(full[kind == "rung"]$rung))
    full[kind == "rung", `:=`(colour = RP_RUNG_PAL[(match(rung, rl) - 1L) %% length(RP_RUNG_PAL) + 1L], shape = RP_RUNG_SHAPE[(seq_len(.N) - 1L) %% length(RP_RUNG_SHAPE) + 1L], linetype = "solid")]
    full[kind == "addon", `:=`(colour = RP_ADDON_PAL[(seq_len(.N) - 1L) %% length(RP_ADDON_PAL) + 1L], shape = RP_ADDON_SHAPE[(seq_len(.N) - 1L) %% length(RP_ADDON_SHAPE) + 1L], linetype = "22")]
    full[feature_set %in% features, .(feature_set, label, order, kind, source, colour, shape, linetype)]
}
# the grid factors named in the 'situation' selectors of controls.tsv (fam_share>=0.3|fst>=0.1;... -> fam_share, fst)
# trait: keep only the situation rows whose traits column names it (NULL: all rows)
rp_situation_factors <- function(controls, trait = NULL) {
    x <- controls[kind == "situation"]
    if (!is.null(trait) && "traits" %in% names(x)) x <- x[vapply(strsplit(as.character(traits), ","), function(t) !length(t) || all(is.na(t)) || trait %in% trimws(t), NA)]
    if (!nrow(x)) return(data.table::data.table(factor = character(0), features = character(0)))
    f <- lapply(x$cells, function(sel) unique(regmatches(sel, gregexpr("[A-Za-z_0-9]+(?=(>=|<=|!=|=|>|<))", sel, perl = TRUE))[[1]]))
    d <- data.table::data.table(factor = unlist(f), feature = rep(x$feature, lengths(f)))
    d[, .(features = paste(unique(feature), collapse = ", ")), by = factor]
}
# cutoffs in force for each id: data.table(method_id, spa_cutoff, firth_events, refit_p)
rp_cutoffs <- function(ids, sweeps = ss_sweeps()) {
    out <- data.table::data.table(method_id = ids, spa_cutoff = RP_CUT_DEFAULT[["spa_cutoff"]], firth_events = RP_CUT_DEFAULT[["firth_events"]], refit_p = RP_CUT_DEFAULT[["refit_p"]])
    tg <- rp_tag(ids)
    for (i in which(!is.na(tg))) {
        a <- sweeps$args[match(tg[i], sweeps$tag)]
        if (is.na(a)) next
        a <- ss_kv(a); for (k in intersect(names(a), names(RP_CUT_DEFAULT))) data.table::set(out, i, k, as.numeric(a[[k]]))
    }
    out
}
# the headline test of each method x trait among the tests it produced (one curve per method in the plots, one cell on the scoreboard)
RP_HEADLINE <- c("mega_joint", "mega_re2", "mrmega", "re2", "fe", "joint", "total", "primary", "acat", "shared", "mega_main", "het")
rp_headline <- function(d) {
    u <- unique(d[, .(method_id, trait, analysis, test)])
    u[, rank := match(test, RP_HEADLINE)]
    u <- u[!is.na(rank)][order(rank)]
    u[, .(test = test[1]), by = .(method_id, trait, analysis)]
}

# --- intervals ------------------------------------------------------------------------------------------------------------
# rp_ci(x, n): exact binomial 95 % interval (ss_binom_ci), NA where n is 0.
# With the replicate sums (C clusters, sx2 = sum x_c^2, sxn = sum x_c n_c, sn2 = sum n_c^2) also the interval on the
# effective counts x / deff, n / deff, where deff = max(1, between-replicate variance of the rate / binomial variance):
# the variants of one replicate share one outcome, so they are not independent tests.
rp_ci <- function(x, n, C = NULL, sx2 = NULL, sxn = NULL, sn2 = NULL) {
    ok <- !is.na(n) & n > 0
    bin <- function(x, n) { o <- data.table::data.table(lo = rep(NA_real_, length(n)), hi = NA_real_); if (any(ok)) { b <- ss_binom_ci(x[ok], n[ok]); o[ok, `:=`(lo = b$lo, hi = b$hi)] }; o }
    b <- bin(x, n); out <- data.table::data.table(lo = b$lo, hi = b$hi)
    if (!is.null(C)) {
        r <- x / n; vb <- r * (1 - r) / n
        vc <- ifelse(C > 1, C / (C - 1) * pmax(0, sx2 - 2 * r * sxn + r^2 * sn2) / n^2, NA_real_)
        deff <- ifelse(ok & is.finite(vc) & vb > 0, pmax(1, vc / vb), 1)
        b2 <- bin(x / deff, n / deff)
        out[, `:=`(deff = deff, lo_rep = b2$lo, hi_rep = b2$hi)]
    }
    out[]
}
rp_flag <- function(lo, hi, alpha, resolvable) ifelse(resolvable != 1 | is.na(lo), "unresolved", ifelse(lo > alpha, "above", ifelse(hi < alpha, "below", "inside")))
# the level a pool of n null tests is read at: `main` when it expects >= min_expected rejections, else the smallest
# level of SS_ALPHAS that does (NA when none does)
rp_read_alpha <- function(n, main, min_expected) {
    a <- sort(SS_ALPHAS)
    vapply(n, function(k) { if (is.na(k)) return(NA_real_); if (k * main >= min_expected) return(main); r <- a[a > main & k * a >= min_expected]; if (length(r)) r[1] else NA_real_ }, 1)
}

# --- histogram of -log10 p -----------------------------------------------------------------------------------------------
rp_bin <- function(p) pmin(as.integer(-log10(pmax(p, 1e-300)) / RP_BIN_W), RP_BIN_MAX)
# the -log10 p above which a share q of the tests lies (the q-quantile of p), linear inside the bin it falls in
rp_hist_crit <- function(bin, n, q) {
    o <- order(bin, decreasing = TRUE); b <- bin[o]; nn <- n[o]; cs <- cumsum(nn); target <- q * cs[length(cs)]
    i <- which(cs >= target - 1e-9)[1]; prev <- if (i > 1) cs[i - 1] else 0
    (b[i] + 1 - (target - prev) / nn[i]) * RP_BIN_W
}
# number of tests with -log10 p >= L
rp_hist_tail <- function(bin, n, L) { b0 <- floor(L / RP_BIN_W + 1e-9); sum(n[bin > b0]) + sum(n[bin == b0]) * max(0, min(1, b0 + 1 - L / RP_BIN_W)) }

# --- one block's context: which variants are null / causal, and the true effects --------------------------------------------
# Only the dataset's small tables are read (variants.tsv, truth.tsv, samples.tsv): they stay when the haplotype files
# of a block are deleted. Truth of anc<k>: truth.tsv. Truth of total / shared / fe / mega_main: the mean over backgrounds
# weighted by the expected ALT count on each (af_k x the stratum's summed true ancestry q_k).
#   truth   (bias, coverage: effect.tsv, rule 4): column beta_marginal of truth.tsv when the file has it (the marginal,
#           non-collapsible effect every method estimates for binary and tte; finding S9), a row without one falls back to
#           beta; else beta. mrd: no truth (NA). Which column was used: basis (effect_truth.tsv).
#   dtruth  (sign, which background carries the effect: direction.tsv, power_pattern.tsv, claims.tsv): always the planted
#           beta, mrd included (its transform is monotone, so the sign and the zeros hold on the latent scale).
#   pattern the planted effect pattern of each trait x causal variant.
.rp_truth_tests <- function(tr, col, v, s, K) {
    if (!nrow(tr)) return(NULL)
    b <- tr[[col]]
    anc <- data.table::data.table(trait = tr$trait, variant_id = tr$variant_id, test = paste0("anc", tr$k), truth = b)
    strata <- c("ALL", unique(as.character(s$group)))
    qs <- sapply(strata, function(g) { i <- if (g == "ALL") rep(TRUE, nrow(s)) else s$group == g; vapply(seq_len(K), function(k) sum(s[[paste0("q_", k)]][i]), 1) })
    qs <- matrix(qs, nrow = K, dimnames = list(NULL, strata))
    af <- as.matrix(v[match(tr$variant_id, variant_id), paste0("af_", seq_len(K)), with = FALSE])
    afk <- af[cbind(seq_len(nrow(tr)), tr$k)]
    tot <- data.table::rbindlist(lapply(strata, function(g) {
        w <- afk * qs[tr$k, g]
        a <- data.table::data.table(trait = tr$trait, variant_id = tr$variant_id, w = w, wb = w * b)[, .(truth = sum(wb) / sum(w)), by = .(trait, variant_id)]
        a[, stratum := g]; a }))
    tot <- tot[is.finite(truth)]
    tot <- tot[, .(test = c("total", "shared", "fe", "mega_main")), by = .(trait, variant_id, stratum, truth)]
    anc <- anc[, .(stratum = strata), by = .(trait, variant_id, test, truth)]
    rbind(tot[, .(trait, stratum, variant_id, test, truth)], anc[, .(trait, stratum, variant_id, test, truth)])
}
rp_block_context <- function(data_dir) {
    need <- file.path(data_dir, c("variants.tsv", "truth.tsv", "samples.tsv"))
    if (!all(file.exists(need))) return(list(problem = paste0("dataset tables missing (", paste(basename(need)[!file.exists(need)], collapse = ", "), "): the block is not summarised")))
    v <- ss_fread(need[1]); tr <- ss_fread(need[2], colClasses = list(character = c("trait", "variant_id"))); s <- ss_fread(need[3])
    K <- sum(grepl("^af_[0-9]+$", names(v)))
    if (!"pattern" %in% names(tr)) tr[, pattern := NA_character_]
    te <- tr[trait != "mrd"]
    has_m <- "beta_marginal" %in% names(te)
    te[, beta_eff := if (has_m) ifelse(is.finite(beta_marginal), beta_marginal, beta) else beta]
    basis <- list(truth_column = if (!has_m) "beta" else if (nrow(te) && all(!is.finite(te$beta_marginal))) "beta (beta_marginal empty)" else if (any(!is.finite(te$beta_marginal))) "beta_marginal (beta where missing)" else "beta_marginal",
                  n_truth_rows = nrow(te), n_fallback_beta = if (has_m) sum(!is.finite(te$beta_marginal)) else nrow(te))
    pat <- if (nrow(tr)) tr[, .(pattern = pattern[1]), by = .(trait, variant_id)] else NULL
    list(vset = v[set %in% c("null", "causal"), .(variant_id, set)], truth = .rp_truth_tests(te, "beta_eff", v, s, K), dtruth = .rp_truth_tests(tr, "beta", v, s, K),
         pattern = pat, basis = basis, K = K)
}

# --- reduce one chunk of a result table to additive counts -------------------------------------------------------------------
.rp_xn <- paste0("x", seq_along(SS_ALPHAS))
.rp_count <- function(d, by) {
    if (!nrow(d)) return(NULL)
    d[, c(list(n = .N), setNames(lapply(SS_ALPHAS, function(a) sum(p <= a)), .rp_xn)), by = by]
}
# level-1 (parent) test of the hierarchical claim "variant, then which background" (Yekutieli 2008): the Cauchy
# combination for the version that has it, else the K-df joint test
.rp_parent_test <- function(id) ifelse(rp_feature(sub("#.*$", "", id)) %in% "acat", "acat", "joint")
# the parent rows a chunk's per-background claims are gated on: mode B rows of the level-1 test with p <= max(SS_ALPHAS)
.rp_parents <- function(d) { x <- d[analysis == "la" & test == .rp_parent_test(method_id) & p <= max(SS_ALPHAS)]
    x[, .(method_id, trait, rep, stratum, variant_id, ptest = test, pp = p)] }
.rp_xr <- paste0("r", seq_along(SS_ALPHAS)); .rp_xw <- paste0("w", seq_along(SS_ALPHAS))
.rp_xl <- paste0("l", seq_along(SS_ALPHAS)); .rp_xc <- paste0("c", seq_along(SS_ALPHAS)); .rp_xf <- paste0("f", seq_along(SS_ALPHAS)); .rp_xs <- paste0("s", seq_along(SS_ALPHAS))
# d: rows of RP_READ_COLS; ctx: rp_block_context(); ref: the base-version rows to pair with (or NULL: take them from d);
# parents: the level-1 rows for the claims (or NULL: take them from d);
# returns a list of small tables (cnt, hist, eff, rules, cut, paired, dir, pat, clm)
rp_reduce_chunk <- function(d, ctx, sweeps, R, ref = NULL, parents = NULL) {
    d <- d[status == "ok" & variant_id != "*" & !is.na(p)]
    d[ctx$vset, set := i.set, on = "variant_id"]
    d <- d[!is.na(set)]
    if (!nrow(d)) return(list())
    d[, lp := -log10(pmax(p, 1e-300))]
    out <- list()
    out$cnt <- .rp_count(d, c(RP_KEYS, "set", "rep"))
    d[, bin := pmin(as.integer(lp / RP_BIN_W), RP_BIN_MAX)]
    out$hist <- d[, .(n = .N), by = c(RP_KEYS, "set", "bin")]
    # effect estimates of the causal variants
    if (!is.null(ctx$truth)) {
        e <- d[set == "causal" & is.finite(beta) & is.finite(se)]
        if (nrow(e)) {
            e[ctx$truth, truth := i.truth, on = c("trait", "stratum", "variant_id", "test")]
            e <- e[!is.na(truth)]
            if (nrow(e)) out$eff <- e[, .(n_est = .N, s_truth = sum(truth), s_err = sum(beta - truth), s_err2 = sum((beta - truth)^2), s_se = sum(se),
                                          n_cover = sum(abs(beta - truth) <= stats::qnorm(0.975) * se)), by = RP_KEYS]
        }
    }
    # direction (Cao 2024): causal tests with a nonzero planted effect and an estimate; a rejection counts as right-signed
    # when sign(beta) = sign(truth), wrong-signed when they are opposite
    if (!is.null(ctx$dtruth)) {
        e <- d[set == "causal" & is.finite(beta)]
        if (nrow(e)) {
            e[ctx$dtruth, dt := i.truth, on = c("trait", "stratum", "variant_id", "test")]
            e <- e[!is.na(dt) & dt != 0]
            if (nrow(e)) out$dir <- e[, c(list(n = .N), setNames(lapply(SS_ALPHAS, function(a) sum(p <= a)), .rp_xn),
                                          setNames(lapply(SS_ALPHAS, function(a) sum(p <= a & sign(beta) == sign(dt))), .rp_xr),
                                          setNames(lapply(SS_ALPHAS, function(a) sum(p <= a & sign(beta) == -sign(dt))), .rp_xw)), by = RP_KEYS]
        }
    }
    # power by planted effect pattern (Gablenz 2026: "global" vs "local" power): scope 'variant' for every test that is not
    # per background; for anc<k>: 'background_effect' where background k carries an effect, 'background_null' where it does not
    if (!is.null(ctx$pattern)) {
        e <- d[set == "causal"]
        e[ctx$pattern, pattern := i.pattern, on = c("trait", "variant_id")]
        e <- e[!is.na(pattern)]
        if (nrow(e)) {
            e[, scope := "variant"]
            if (!is.null(ctx$dtruth) && any(grepl("^anc[0-9]+$", e$test))) {
                e[ctx$dtruth, dt := i.truth, on = c("trait", "stratum", "variant_id", "test")]
                e[grepl("^anc[0-9]+$", test), scope := ifelse(is.na(dt), NA_character_, ifelse(dt != 0, "background_effect", "background_null"))]
                e <- e[!is.na(scope)]
            }
            if (nrow(e)) out$pat <- .rp_count(e, c(RP_KEYS, "pattern", "scope"))
        }
    }
    # claims (Yekutieli 2008): level 1 = the variant's parent test at each alpha; level 2, only where level 1 passed = each
    # background k whose anc<k> p is at most claims.level2_alpha / K. A claim is false when background k carries no
    # planted effect (every claim at a null variant is false); s = right claim with the wrong sign.
    la <- d[analysis == "la"]
    if (nrow(la)) {
        par_here <- la[test == .rp_parent_test(method_id)]
        cl <- list()
        if (nrow(par_here)) cl[[1]] <- par_here[, c(list(n_parent = .N), setNames(lapply(SS_ALPHAS, function(a) sum(p <= a)), .rp_xl)), by = c(RP_KEYS, "set")]
        ch <- la[grepl("^anc[0-9]+$", test)]
        if (nrow(ch)) {
            if (is.null(parents)) parents <- .rp_parents(d)
            ch <- ch[parents, on = c("method_id", "trait", "rep", "stratum", "variant_id"), nomatch = NULL]
            if (nrow(ch)) {
                if (!is.null(ctx$dtruth)) ch[ctx$dtruth, dt := i.truth, on = c("trait", "stratum", "variant_id", "test")] else ch[, dt := NA_real_]
                a2 <- R$claims.level2_alpha / ctx$K
                ch[, `:=`(claim = p <= a2, false = set == "null" | (!is.na(dt) & dt == 0), swrong = set == "causal" & !is.na(dt) & dt != 0 & is.finite(beta) & sign(beta) == -sign(dt))]
                ch[, test := ptest]
                cl[[2]] <- ch[, c(setNames(lapply(SS_ALPHAS, function(a) sum(pp <= a & claim)), .rp_xc), setNames(lapply(SS_ALPHAS, function(a) sum(pp <= a & claim & false)), .rp_xf),
                                  setNames(lapply(SS_ALPHAS, function(a) sum(pp <= a & claim & swrong)), .rp_xs)), by = c(RP_KEYS, "set")]
            }
        }
        cl <- cl[!vapply(cl, is.null, NA)]
        if (length(cl)) { x <- data.table::rbindlist(cl, use.names = TRUE, fill = TRUE)
            for (cc in setdiff(c("n_parent", .rp_xl, .rp_xc, .rp_xf, .rp_xs), RP_KEYS)) { if (!cc %in% names(x)) x[, (cc) := 0L]; data.table::set(x, which(is.na(x[[cc]])), cc, 0L) }
            out$clm <- x }
    }
    nl <- d[set == "null"]
    # rules: fired / not fired, and the band just below / just above each rule's cutoff (by the quantity the rule reads)
    if (nrow(nl) && any(!is.na(nl$rule_spa) | !is.na(nl$rule_firth) | !is.na(nl$rule_refit))) {
        cut <- rp_cutoffs(unique(nl$method_id), sweeps)
        rl <- list(); ct <- list()
        for (r in SS_RULES) {
            x <- nl[!is.na(get(r))]
            if (!nrow(x)) next
            cc <- cut[[RP_RULE_ARG[[r]]]][match(x$method_id, cut$method_id)]
            x[, `:=`(fired = get(r), craw = cc)]
            if (r == "rule_spa") { x[, `:=`(q = stats::qnorm(p_base / 2, lower.tail = FALSE), qf = stats::qnorm(p / 2, lower.tail = FALSE), cv = cc)]
                x[, `:=`(lo = cv - R$cutoff.spa_halfwidth, hi = cv + R$cutoff.spa_halfwidth)]
            } else if (r == "rule_firth") { x[, `:=`(q = mac_events, qf = NA_real_, cv = cc)]; x[, `:=`(lo = cv * R$cutoff.firth_below, hi = cv * R$cutoff.firth_above)]
            } else { x[, `:=`(q = -log10(pmax(p_base, 1e-300)), qf = lp, cv = -log10(cc))]; x[, `:=`(lo = cv - log10(R$cutoff.refit_factor), hi = cv + log10(R$cutoff.refit_factor))] }
            x[, band2 := ifelse(is.na(q), NA_character_, ifelse(q >= lo & q < cv, "just_below", ifelse(q >= cv & q <= hi, "just_above", NA_character_)))]
            a <- .rp_count(x[, band := ifelse(fired == 1L, "fired", "not_fired")], c(RP_KEYS, "band"))
            b <- .rp_count(x[!is.na(band2)][, band := band2], c(RP_KEYS, "band"))
            rl[[r]] <- rbind(a, b)[, rule := r]
            if (r != "rule_firth") {
                x[, ad := abs(lp + log10(pmax(p_base, 1e-300)))]
                ct[[r]] <- x[, c(list(cutoff = craw[1], n_all = .N, obs_below = sum(qf >= lo & qf < cv, na.rm = TRUE), obs_above = sum(qf >= cv & qf <= hi, na.rm = TRUE),
                                      n_bf = sum(band2 == "just_above" & fired == 1L, na.rm = TRUE)),
                                 setNames(lapply(RP_BF_EDGES, function(e) sum(band2 == "just_above" & fired == 1L & ad <= e, na.rm = TRUE)), paste0("bf", seq_along(RP_BF_EDGES)))),
                             by = RP_KEYS][, rule := r]
            }
        }
        if (length(rl)) out$rules <- data.table::rbindlist(rl)
        if (length(ct)) out$cut <- data.table::rbindlist(ct)
    }
    # paired with the base version of the same pooling: same replicate, stratum, variant, test
    ids <- unique(d$method_id); rf <- rp_reference_id(ids); names(rf) <- ids
    if (any(!is.na(rf))) {
        if (is.null(ref)) ref <- d[rp_is_reference(method_id), .(method_id, trait, rep, stratum, variant_id, test, lp)]
        if (nrow(ref)) {
            tg <- d[!is.na(rf[method_id]), c(RP_KEYS, "set", "rep", "variant_id", "lp"), with = FALSE]
            tg[, ref_method_id := rf[method_id]]
            tg[ref, lpr := i.lp, on = c(ref_method_id = "method_id", "trait", "rep", "stratum", "variant_id", "test")]
            tg <- tg[!is.na(lpr)]
            if (nrow(tg)) { tg[, dd := lp - lpr]
                out$paired <- tg[, c(list(n_pairs = .N, s_d = sum(dd), s_ad = sum(abs(dd)), max_ad = max(abs(dd))),
                                     setNames(lapply(RP_DIFF_EDGES, function(e) sum(abs(dd) <= e)), paste0("le", seq_along(RP_DIFF_EDGES)))), by = c(RP_KEYS, "ref_method_id", "set")] }
        }
    }
    out
}
# add up tables of additive counts (every non-key column is summed; `maxcols` take the maximum; `first` the first value)
rp_addup <- function(lst, by, maxcols = character(0), first = character(0)) {
    lst <- lst[!vapply(lst, is.null, NA)]
    if (!length(lst)) return(NULL)
    d <- data.table::rbindlist(lst, use.names = TRUE)
    if (!nrow(d)) return(NULL)
    sc <- setdiff(names(d), c(by, maxcols, first))
    o <- d[, lapply(.SD, sum), by = by, .SDcols = sc]
    if (length(maxcols)) { o2 <- d[, lapply(.SD, max), by = by, .SDcols = maxcols]; o[o2, (maxcols) := mget(paste0("i.", maxcols)), on = by] }
    if (length(first)) { o2 <- d[, lapply(.SD, function(v) v[1]), by = by, .SDcols = first]; o[o2, (first) := mget(paste0("i.", first)), on = by] }
    o[]
}
.rp_parts <- list(cnt = list(by = c(RP_KEYS, "set", "rep")), hist = list(by = c(RP_KEYS, "set", "bin")), eff = list(by = RP_KEYS),
                  rules = list(by = c(RP_KEYS, "rule", "band")), cut = list(by = c(RP_KEYS, "rule"), first = "cutoff"),
                  paired = list(by = c(RP_KEYS, "ref_method_id", "set"), maxcols = "max_ad"),
                  clu = list(by = c(RP_KEYS, "set")), dir = list(by = RP_KEYS), pat = list(by = c(RP_KEYS, "pattern", "scope")), clm = list(by = c(RP_KEYS, "set")))
.rp_merge_parts <- function(a, b, parts = names(.rp_parts)) {
    for (nm in parts) if (!is.null(b[[nm]])) a[[nm]] <- rp_addup(list(a[[nm]], b[[nm]]), .rp_parts[[nm]]$by, .rp_parts[[nm]]$maxcols %||% character(0), .rp_parts[[nm]]$first %||% character(0))
    a
}

# rp_stream(file, chunk_rows, fn): call fn(chunk) for every chunk of a result table (plain or gzip), reading only
# RP_READ_COLS. Returns the number of chunks. The header must be the contract's.
rp_stream <- function(file, chunk_rows, fn) {
    con <- gzfile(file, "rt"); on.exit(close(con))
    hdr <- readLines(con, 1L)
    if (!length(hdr)) ss_stop(file, ": empty file (not even a header)")
    if (!identical(strsplit(hdr, "\t", fixed = TRUE)[[1]], names(SS_RESULT_COLS))) ss_stop(file, ": not a result table (columns differ from the contract)")
    k <- 0L
    repeat {
        ln <- readLines(con, chunk_rows)
        if (!length(ln)) break
        k <- k + 1L
        fn(data.table::fread(text = c(hdr, ln, ""), sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = SS_RESULT_COLS, select = RP_READ_COLS))
        if (length(ln) < chunk_rows) break
    }
    k
}
# rp_reduce_file(file, ctx, ...): the additive counts of one result table. A table of more than one chunk is read twice:
# first for the base-version rows only (they are few), then chunk by chunk against them.
rp_reduce_file <- function(file, ctx, sweeps, R, chunk_rows = 2e6) {
    acc <- list(); first <- NULL; ref <- NULL
    nchunk <- rp_stream(file, chunk_rows, function(d) if (is.null(first)) first <<- d else first <<- FALSE)
    if (nchunk == 0L) return(list())
    if (nchunk == 1L) return(rp_reduce_chunk(first, ctx, sweeps, R))
    first <- NULL; refs <- list(); pars <- list()
    rp_stream(file, chunk_rows, function(d) { x <- d[status == "ok" & rp_is_reference(method_id) & !is.na(p), .(method_id, trait, rep, stratum, variant_id, test, lp = -log10(pmax(p, 1e-300)))]
        refs[[length(refs) + 1L]] <<- x[variant_id %in% ctx$vset$variant_id]
        y <- d[status == "ok" & variant_id %in% ctx$vset$variant_id & !is.na(p)]; pars[[length(pars) + 1L]] <<- .rp_parents(y) })
    ref <- data.table::rbindlist(refs); par <- data.table::rbindlist(pars)
    rp_stream(file, chunk_rows, function(d) acc <<- .rp_merge_parts(acc, rp_reduce_chunk(d, ctx, sweeps, R, ref = ref, parents = par)))
    acc
}
# per-replicate counts of a block -> sums over its replicates (clusters)
.rp_clusters <- function(cnt) {
    if (is.null(cnt)) return(NULL)
    o <- cnt[, c(list(n_tests = sum(n), n_clu = .N, sn2 = sum(as.numeric(n)^2)), lapply(.SD, sum), lapply(.SD, function(v) sum(as.numeric(v)^2)),
                 lapply(.SD, function(v) sum(as.numeric(v) * n))), by = c(RP_KEYS, "set"), .SDcols = .rp_xn]
    data.table::setnames(o, c(RP_KEYS, "set", "n_tests", "n_clu", "sn2", .rp_xn, paste0("sx2_", seq_along(SS_ALPHAS)), paste0("sxn_", seq_along(SS_ALPHAS))))
    o
}

# --- one cell ----------------------------------------------------------------------------------------------------------------
.rp_empty <- function(cols) data.table::as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
.rp_long_alpha <- function(w) {
    if (is.null(w) || !nrow(w)) return(NULL)
    data.table::rbindlist(lapply(seq_along(SS_ALPHAS), function(i) {
        o <- w[, c(RP_KEYS, intersect(c("set", "rule", "band"), names(w)), "n_tests"), with = FALSE]
        o[, `:=`(alpha = SS_ALPHAS[i], n_reject = w[[.rp_xn[i]]])]
        if ("n_clu" %in% names(w)) o[, `:=`(n_clusters = w$n_clu, sx2 = w[[paste0("sx2_", i)]], sxn = w[[paste0("sxn_", i)]], sn2 = w$sn2)]
        o }))
}
# rp_summarise_cell(run_dir, cell_id, ...): read every block of the cell, write summary/cells/<cell_id>/<table>.tsv and
# _DONE. Returns the folder. A cell without results still gets (empty) tables and a row in cells.tsv.
rp_summarise_cell <- function(run_dir, cell_id, R = rp_read_rules(), sweeps = ss_sweeps(), grid = rp_grid(run_dir), chunk_rows = 2e6) {
    out_dir <- file.path(run_dir, "summary", "cells", cell_id)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); unlink(file.path(out_dir, "_DONE"))
    bdirs <- sort(Sys.glob(file.path(run_dir, "results", cell_id, "b*")))
    acc <- list(); calls <- list(); notes <- list(); bases <- list(); n_blocks <- 0L
    note <- function(block, file, problem) { notes[[length(notes) + 1L]] <<- data.table::data.table(cell_id = cell_id, block = block, file = file, problem = problem); ss_warn(cell_id, " ", block, " ", file, ": ", problem) }
    for (bd in bdirs) {
        btag <- basename(bd)
        rf <- sort(Sys.glob(file.path(bd, "*.results.tsv*"))); cf <- sort(Sys.glob(file.path(bd, "*.calls.tsv")))
        for (f in cf) calls[[length(calls) + 1L]] <- tryCatch({ x <- ss_fread(f, colClasses = list(character = c("cell_id", "method_id", "trait", "mode", "analysis", "status")))
            if (!all(SS_CALL_COLS %in% names(x))) stop("columns differ from SS_CALL_COLS"); x[, SS_CALL_COLS, with = FALSE] },
            error = function(e) { note(btag, basename(f), paste("calls table unreadable:", conditionMessage(e))); NULL })
        if (!length(rf)) { note(btag, "", "no result table in this block"); next }
        ctx <- rp_block_context(file.path(run_dir, "data", cell_id, btag))
        if (!is.null(ctx$problem)) { note(btag, "", ctx$problem); next }
        bases[[length(bases) + 1L]] <- data.table::as.data.table(c(list(cell_id = cell_id, block = btag), ctx$basis))
        blk <- list(); nread <- 0L
        for (f in rf) {
            r <- tryCatch(rp_reduce_file(f, ctx, sweeps, R, chunk_rows), error = function(e) { note(btag, basename(f), paste("result table unreadable:", conditionMessage(e))); NULL })
            if (is.null(r)) next
            nread <- nread + 1L; blk <- .rp_merge_parts(blk, r)
        }
        if (!nread) next
        n_blocks <- n_blocks + 1L
        blk$clu <- .rp_clusters(blk$cnt); blk$cnt <- NULL
        acc <- .rp_merge_parts(acc, blk)
    }
    calls <- if (length(calls)) data.table::rbindlist(calls[!vapply(calls, is.null, NA)]) else NULL
    W <- function(name, d, cols) { if (is.null(d) || !nrow(d)) d <- .rp_empty(cols) else { d <- data.table::copy(d); if (!"cell_id" %in% names(d)) d[, cell_id := cell_id]; d <- d[, cols, with = FALSE]; data.table::setorderv(d, intersect(c(SS_SUMMARY_KEYS, "set", "pattern", "scope", "alpha"), cols)) }
        ss_fwrite(d, file.path(out_dir, name)) }
    # type I error (null) and power (causal)
    la <- .rp_long_alpha(acc$clu)
    t1 <- pw <- NULL
    if (!is.null(la)) {
        t1 <- la[set == "null"]
        if (nrow(t1)) { ci <- rp_ci(t1$n_reject, t1$n_tests, t1$n_clusters, t1$sx2, t1$sxn, t1$sn2)
            t1[, `:=`(rate = n_reject / n_tests, ci_lo = ci$lo, ci_hi = ci$hi, design_effect = ci$deff, ci_lo_rep = ci$lo_rep, ci_hi_rep = ci$hi_rep)]
            t1[, `:=`(ratio = rate / alpha, resolvable = as.integer(n_tests * alpha >= R$min_expected))]
            t1[, `:=`(flag = rp_flag(ci_lo, ci_hi, alpha, resolvable), flag_rep = rp_flag(ci_lo_rep, ci_hi_rep, alpha, resolvable))] }
        pw <- la[set == "causal"]
        if (nrow(pw)) { ci <- rp_ci(pw$n_reject, pw$n_tests); pw[, `:=`(power = n_reject / n_tests, ci_lo = ci$lo, ci_hi = ci$hi)] }
    }
    W("type1.tsv", t1, SS_SUMMARY_SPECS$type1); W("calibration.tsv", t1, RP_EXTRA_SPECS$calibration); W("power.tsv", pw, SS_SUMMARY_SPECS$power)
    # lambda and power at matched type I error, both from the histograms
    lam <- pm <- NULL
    if (!is.null(acc$hist)) {
        hn <- acc$hist[set == "null"]
        if (nrow(hn)) {
            lam <- hn[, { N <- sum(n); .(quantile = SS_LAMBDA_Q, n_tests = N, lambda = vapply(SS_LAMBDA_Q, function(q) stats::qchisq(10^(-rp_hist_crit(bin, n, q)), 1, lower.tail = FALSE) / stats::qchisq(q, 1, lower.tail = FALSE), 1)) }, by = RP_KEYS]
            crit <- hn[, { N <- sum(n); a <- SS_ALPHAS[N * SS_ALPHAS >= R$min_expected]; if (length(a)) .(alpha = a, n_null = N, L = vapply(a, function(q) rp_hist_crit(bin, n, q), 1)) else NULL }, by = RP_KEYS]
            hc <- acc$hist[set == "causal"]
            if (nrow(crit) && nrow(hc)) {
                pm <- merge(crit, hc, by = RP_KEYS, allow.cartesian = TRUE)[, .(n_tests = sum(n), n_reject = rp_hist_tail(bin, n, L[1])), by = c(RP_KEYS, "alpha", "n_null", "L")]
                ci <- rp_ci(round(pm$n_reject), pm$n_tests)
                pm[, `:=`(crit_p = 10^(-L), n_reject = round(n_reject, 2), power = n_reject / n_tests, ci_lo = ci$lo, ci_hi = ci$hi)]
            }
        }
    }
    W("lambda.tsv", lam, SS_SUMMARY_SPECS$lambda); W("power_matched.tsv", pm, RP_EXTRA_SPECS$power_matched)
    W("hist.tsv.gz", acc$hist, RP_EXTRA_SPECS$hist)
    ef <- acc$eff
    if (!is.null(ef)) ef <- ef[, .(method_id, trait, mode, analysis, stratum, test, n_est, truth_mean = s_truth / n_est, bias = s_err / n_est,
                                   rel_bias = ifelse(abs(s_truth) > 0, s_err / s_truth, NA_real_),
                                   emp_sd = ifelse(n_est > 1, sqrt(pmax(0, s_err2 - s_err^2 / n_est) / (n_est - 1)), NA_real_), mean_se = s_se / n_est,
                                   coverage95 = n_cover / n_est, rmse = sqrt(s_err2 / n_est))][, se_ratio := mean_se / emp_sd]
    W("effect.tsv", ef, SS_SUMMARY_SPECS$effect)
    W("effect_truth.tsv", if (length(bases)) data.table::rbindlist(bases) else NULL, RP_EXTRA_SPECS$effect_truth)
    # direction, power by pattern, claims: long over alpha
    dr <- NULL
    if (!is.null(acc$dir)) { w <- acc$dir
        dr <- data.table::rbindlist(lapply(seq_along(SS_ALPHAS), function(i) w[, c(mget(RP_KEYS), list(alpha = SS_ALPHAS[i], n_tests = n, n_reject = get(.rp_xn[i]), n_right_sign = get(.rp_xr[i]), n_wrong_sign = get(.rp_xw[i])))]))
        a <- rp_ci(dr$n_right_sign, dr$n_tests); b <- rp_ci(dr$n_wrong_sign, dr$n_reject)
        dr[, `:=`(power = n_reject / n_tests, dir_power = n_right_sign / n_tests, dir_power_lo = a$lo, dir_power_hi = a$hi,
                  sign_error = ifelse(n_reject > 0, n_wrong_sign / n_reject, NA_real_), sign_error_lo = b$lo, sign_error_hi = b$hi)] }
    W("direction.tsv", dr, RP_EXTRA_SPECS$direction)
    pp <- NULL
    if (!is.null(acc$pat)) { w <- acc$pat
        pp <- data.table::rbindlist(lapply(seq_along(SS_ALPHAS), function(i) w[, c(mget(c(RP_KEYS, "pattern", "scope")), list(alpha = SS_ALPHAS[i], n_tests = n, n_reject = get(.rp_xn[i])))]))
        ci <- rp_ci(pp$n_reject, pp$n_tests); pp[, `:=`(power = n_reject / n_tests, ci_lo = ci$lo, ci_hi = ci$hi)] }
    W("power_pattern.tsv", pp, RP_EXTRA_SPECS$power_pattern)
    cm <- NULL
    if (!is.null(acc$clm)) { w <- acc$clm
        cm <- data.table::rbindlist(lapply(seq_along(SS_ALPHAS), function(i) w[, c(mget(c(RP_KEYS, "set")), list(alpha = SS_ALPHAS[i], level2_alpha = R$claims.level2_alpha, n_parent = n_parent, n_level1 = get(.rp_xl[i]),
                                                                                   n_claims = get(.rp_xc[i]), n_false_claims = get(.rp_xf[i]), n_sign_wrong = get(.rp_xs[i])))]))
        cm[, false_claim_rate := ifelse(n_claims > 0, n_false_claims / n_claims, NA_real_)] }
    W("claims.tsv", cm, RP_EXTRA_SPECS$claims)
    rl <- NULL
    if (!is.null(acc$rules)) { rl <- .rp_long_alpha(data.table::setnames(data.table::copy(acc$rules), "n", "n_tests")); ci <- rp_ci(rl$n_reject, rl$n_tests); rl[, `:=`(rate = n_reject / n_tests, ci_lo = ci$lo, ci_hi = ci$hi)] }
    if (!is.null(rl)) data.table::setorderv(rl, intersect(c("method_id", "trait", "mode", "analysis", "stratum", "test", "rule", "band", "alpha"), names(rl)))   # same order whatever the chunking
    W("rules.tsv", rl, SS_SUMMARY_SPECS$rules)
    ct <- acc$cut
    if (!is.null(ct)) { ct <- data.table::copy(ct)
        mass <- function(rule, cv, side) { if (rule == "rule_spa") { w <- R$cutoff.spa_halfwidth; if (side == "below") 2 * (stats::pnorm(cv) - stats::pnorm(cv - w)) else 2 * (stats::pnorm(cv + w) - stats::pnorm(cv)) }
            else { f <- R$cutoff.refit_factor; if (side == "below") 10^(-cv) * (f - 1) else 10^(-cv) * (1 - 1 / f) } }
        ct[, cv := ifelse(rule == "rule_refit", -log10(cutoff), cutoff)]
        ct[, `:=`(exp_below = n_all * mapply(mass, rule, cv, "below"), exp_above = n_all * mapply(mass, rule, cv, "above"), n_both_forms = n_bf)]
        data.table::setnames(ct, paste0("bf", seq_along(RP_BF_EDGES)), paste0("bf_le_", RP_BF_EDGES)) }
    W("cutoff.tsv", ct, RP_EXTRA_SPECS$cutoff)
    pr <- acc$paired
    if (!is.null(pr)) pr <- pr[, c(mget(c(RP_KEYS, "ref_method_id", "set", "n_pairs")), list(mean_diff = s_d / n_pairs, mean_abs_diff = s_ad / n_pairs, `share_le_0.001` = le1 / n_pairs,
                                   `share_le_0.01` = le2 / n_pairs, `share_le_0.1` = le3 / n_pairs, max_abs_diff = max_ad))]
    W("paired.tsv", pr, RP_EXTRA_SPECS$paired)
    # runtime and status from the calls tables
    rt <- st <- NULL; reps_done <- 0L
    if (!is.null(calls) && nrow(calls)) {
        calls[, kind := ifelse(status == "ok", "ok", ifelse(status %in% c("not_applicable", "not_installed"), status, "failed"))]
        rt <- calls[, .(n_calls = .N, n_ok = sum(kind == "ok"), n_not_applicable = sum(kind == "not_applicable"), n_not_installed = sum(kind == "not_installed"), n_failed = sum(kind == "failed"),
                        sec_total = sum(runtime_sec, na.rm = TRUE), sec_median = if (any(kind == "ok")) stats::median(runtime_sec[kind == "ok"], na.rm = TRUE) else NA_real_,
                        sec_per_1k_tests = if (sum(as.numeric(n_ok)[kind == "ok"], na.rm = TRUE) > 0) 1000 * sum(runtime_sec[kind == "ok"], na.rm = TRUE) / sum(as.numeric(n_ok)[kind == "ok"], na.rm = TRUE) else NA_real_),
                    by = .(method_id, trait, mode, analysis)]
        st <- calls[, .(n_calls = .N), by = .(method_id, trait, mode, analysis, status)]
        reps_done <- nrow(unique(calls[kind == "ok", .(block, rep)]))
    }
    W("runtime.tsv", rt, SS_SUMMARY_SPECS$runtime); W("status.tsv", st, SS_SUMMARY_SPECS$status)
    planned <- if (!is.null(grid) && cell_id %in% grid$cell_id) as.integer(grid$n_blocks[grid$cell_id == cell_id]) else NA_integer_
    W("cells.tsv", data.table::data.table(cell_id = cell_id, blocks_planned = planned, blocks_simulated = length(Sys.glob(file.path(run_dir, "data", cell_id, "b*", "_DONE"))),
                                          blocks_analysed = n_blocks, replicates_analysed = reps_done), SS_SUMMARY_SPECS$cells)
    W("notes.tsv", if (length(notes)) data.table::rbindlist(notes) else NULL, RP_EXTRA_SPECS$notes)
    ss_atomic(file.path(out_dir, "_DONE"), function(tmp) writeLines(format(Sys.time(), "%F %T"), tmp))
    out_dir
}

# --- the whole study: append the cells, pool, apply the pass rules ------------------------------------------------------------
.rp_aeq <- function(a, b) !is.na(a) & !is.na(b) & abs(a / b - 1) < 1e-6
# rp_judge(d, by, R): pass rule 1 on pooled counts. d: by-columns + alpha, n_tests, n_reject, n_clusters, sx2, sxn, sn2.
# One row per by-group: the level read, observed / expected with its interval, and the verdict
# (pass / fail_inflated / fail_conservative / not_resolvable); `provisional` = 1 when read above type1.alpha_main.
# fail_min_expected (scoreboard): a would-be fail is kept only when the level it was read at expects at least this many
# null rejections (n_tests x alpha) and the interval excludes observed / expected = 1; otherwise the verdict is
# too_few_nulls. NULL = no such condition (pass rule 1 itself).
rp_judge <- function(d, by, R, fail_min_expected = NULL) {
    cols <- c(by, "alpha_read", "provisional", "n_tests", "n_reject", "ratio", "ci_lo", "ci_hi", "ratio_tail", "ci_lo_tail", "verdict")
    if (is.null(d) || !nrow(d)) return(.rp_empty(cols))
    d <- data.table::copy(d)
    ci <- rp_ci(d$n_reject, d$n_tests, d$n_clusters, d$sx2, d$sxn, d$sn2)
    rep_ci <- R$type1.interval == "replicate"
    d[, `:=`(ratio = n_reject / n_tests / alpha, ci_lo = (if (rep_ci) ci$lo_rep else ci$lo) / alpha, ci_hi = (if (rep_ci) ci$hi_rep else ci$hi) / alpha)]
    d[, alpha_read := rp_read_alpha(max(n_tests), R$type1.alpha_main, R$min_expected), by = by]
    m <- d[.rp_aeq(alpha, alpha_read)]
    m[, provisional := as.integer(!.rp_aeq(alpha_read, R$type1.alpha_main))]
    m[, verdict := ifelse(ci_lo > R$type1.inflated_lo_main, "fail_inflated", ifelse(ci_hi < R$type1.conservative_hi_main, "fail_conservative", "pass"))]
    if (R$type1.provisional == 0) m[provisional == 1L, verdict := "not_resolvable"]
    tl <- d[.rp_aeq(alpha, R$type1.alpha_tail) & n_tests * alpha >= R$min_expected, c(by, "ratio", "ci_lo"), with = FALSE]
    data.table::setnames(tl, c("ratio", "ci_lo"), c("ratio_tail", "ci_lo_tail"))
    m <- merge(m, tl, by = by, all.x = TRUE)
    m[, tail_fail := !is.na(ci_lo_tail) & ci_lo_tail > R$type1.inflated_lo_tail & verdict == "pass"]
    if (!is.null(fail_min_expected)) {
        main_ok <- m$n_tests * m$alpha >= fail_min_expected & (m$ci_lo > 1 | m$ci_hi < 1)
        m[grepl("^fail", verdict) & !main_ok, verdict := "too_few_nulls"]
        nt <- d[.rp_aeq(alpha, R$type1.alpha_tail), c(by, "n_tests"), with = FALSE]; data.table::setnames(nt, "n_tests", "n_tail")
        m <- merge(m, nt, by = by, all.x = TRUE)
        m[tail_fail == TRUE & !(n_tail * R$type1.alpha_tail >= fail_min_expected & ci_lo_tail > 1), `:=`(tail_fail = FALSE, verdict = "too_few_nulls")]
    }
    m[tail_fail == TRUE, verdict := "fail_inflated"]
    nr <- unique(d[is.na(alpha_read), by, with = FALSE])
    if (nrow(nr)) { nr[, `:=`(alpha_read = NA_real_, provisional = NA_integer_, n_tests = NA_real_, n_reject = NA_real_, ratio = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                              ratio_tail = NA_real_, ci_lo_tail = NA_real_, verdict = "not_resolvable")]; m <- rbind(m[, cols, with = FALSE], nr[, cols, with = FALSE]) }
    m[, cols, with = FALSE]
}
.rp_sum_cal <- function(d, by) d[, .(n_tests = sum(as.numeric(n_tests)), n_reject = sum(as.numeric(n_reject)), n_clusters = sum(as.numeric(n_clusters)), sx2 = sum(as.numeric(sx2)),
                                     sxn = sum(as.numeric(sxn)), sn2 = sum(as.numeric(sn2))), by = by]
.rp_cells_txt <- function(x) { x <- sort(unique(x)); if (length(x) > 6) paste0(paste(x[1:6], collapse = ","), ",... (", length(x), ")") else paste(x, collapse = ",") }

# .rp_gzip_to(src, dest): compress a text file to dest in blocks (one gzip member), atomically; src is removed
.rp_gzip_to <- function(src, dest) {
    part <- paste0(dest, ".part", Sys.getpid()); on.exit(unlink(part), add = TRUE)
    inp <- file(src, "rb"); out <- gzfile(part, "wb")
    ok <- tryCatch({ repeat { b <- readBin(inp, raw(), 4194304L); if (!length(b)) break; writeBin(b, out) }; TRUE }, finally = { close(inp); close(out) })
    if (!isTRUE(ok) || !file.rename(part, dest)) ss_stop("could not write ", dest)
    unlink(src); invisible(dest)
}
# rp_merge(run_dir, ...): concatenate the cells' tables into summary/<table>.tsv (one cell in memory at a time), then
# the study-level tables. Returns the summary folder.
rp_merge <- function(run_dir, R = rp_read_rules(), controls = rp_read_controls(), grid = rp_grid(run_dir), registry = ss_registry()) {
    sdir <- file.path(run_dir, "summary"); dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
    cdirs <- sort(dirname(Sys.glob(file.path(sdir, "cells", "*", "_DONE"))))
    specs <- c(SS_SUMMARY_SPECS, RP_EXTRA_SPECS)
    fname <- function(nm) if (nm == "hist") "hist.tsv.gz" else paste0(nm, ".tsv")
    # the merge files are plain text while they grow: appending to a .gz with fwrite() gives a file gzip refuses under
    # data.table 1.18 (it is fine under 1.14); hist is compressed once, at the end (.rp_gzip_to)
    tmp <- setNames(file.path(sdir, paste0(".merge", Sys.getpid(), ".", names(specs), ".tsv")), names(specs))
    on.exit(unlink(tmp[file.exists(tmp)]), add = TRUE)
    for (nm in names(specs)) data.table::fwrite(.rp_empty(specs[[nm]]), tmp[[nm]], sep = "\t", quote = FALSE)
    keep <- list(cal = list(), pw = list(), paired = list(), rules = list(), cut = list(), eff = list(), status = list(), heads = list(), dir = list(), pat = list(), clm = list(), basis = list())
    K5 <- c("method_id", "trait", "mode", "analysis", "test")
    for (cd in cdirs) for (nm in names(specs)) {
        f <- file.path(cd, fname(nm)); if (!file.exists(f)) ss_stop("cell summary incomplete: ", f, " is missing (rerun summarise.R --cell_id ", basename(cd), ")")
        d <- data.table::fread(f, sep = "\t", header = TRUE, na.strings = "NA", quote = "", colClasses = list(character = intersect(c("cell_id", "method_id", "trait", "mode", "analysis", "stratum", "test", "status", "rule", "band", "set", "ref_method_id", "block", "file", "problem", "pattern", "scope", "truth_column"), specs[[nm]])))
        if (!identical(names(d), specs[[nm]])) ss_stop(f, ": columns differ from the summary contract")
        if (!nrow(d)) next
        data.table::fwrite(d, tmp[[nm]], sep = "\t", quote = FALSE, na = "NA", append = TRUE)
        if (nm == "calibration") { keep$heads[[cd]] <- unique(d[, .(method_id, trait, analysis, test)])
            keep$cal[[cd]] <- .rp_sum_cal(d[!rp_is_sweep(method_id)], c("cell_id", K5, "alpha")) }
        if (nm == "power") keep$pw[[cd]] <- d[!rp_is_sweep(method_id), .(n_tests = sum(as.numeric(n_tests)), n_reject = sum(as.numeric(n_reject))), by = c("cell_id", K5, "alpha")]
        if (nm == "paired") keep$paired[[cd]] <- d[!rp_is_sweep(method_id), .(n_pairs = sum(n_pairs), n_le = sum(n_pairs * get(paste0("share_le_", R$control.median_abs_dlog10p))), s_ad = sum(n_pairs * mean_abs_diff), max_abs_diff = max(max_abs_diff)),
                                              by = c("cell_id", K5, "ref_method_id", "set")]
        if (nm == "rules") keep$rules[[cd]] <- d[rule == "rule_firth" & band %in% c("just_below", "just_above"), .(n_tests = sum(as.numeric(n_tests)), n_reject = sum(as.numeric(n_reject))), by = c(K5, "rule", "band", "alpha")]
        if (nm == "cutoff") keep$cut[[cd]] <- d[, c(list(cutoff = cutoff[1]), lapply(.SD, function(v) sum(as.numeric(v)))), by = c(K5, "rule"), .SDcols = setdiff(RP_EXTRA_SPECS$cutoff, c(SS_SUMMARY_KEYS, "rule", "cutoff"))]
        if (nm == "effect") keep$eff[[cd]] <- d[!rp_is_sweep(method_id) & !is.na(coverage95), .(n_est = sum(n_est), n_cover = sum(coverage95 * n_est)), by = K5]
        if (nm == "status") keep$status[[cd]] <- d
        ra <- function(x) x[!rp_is_sweep(method_id) & .rp_aeq(alpha, R$readout.alpha)]
        if (nm == "direction") keep$dir[[cd]] <- ra(d)[, .(n_tests = sum(n_tests), n_reject = sum(n_reject), n_right = sum(n_right_sign), n_wrong = sum(n_wrong_sign)), by = c("cell_id", K5)]
        if (nm == "power_pattern") keep$pat[[cd]] <- ra(d)[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = c("cell_id", K5, "pattern", "scope")]
        if (nm == "claims") keep$clm[[cd]] <- ra(d)[, .(n_claims = sum(n_claims), n_false = sum(n_false_claims)), by = c("cell_id", K5)]
        if (nm == "effect_truth") keep$basis[[cd]] <- d
    }
    for (nm in names(specs)) { dest <- file.path(sdir, fname(nm))
        if (grepl("\\.gz$", dest)) .rp_gzip_to(tmp[[nm]], dest) else if (!file.rename(tmp[[nm]], dest)) ss_stop("could not write ", dest) }
    bind <- function(l) if (length(l)) data.table::rbindlist(l) else NULL
    cal <- bind(keep$cal); pw <- bind(keep$pw); paired <- bind(keep$paired); status <- bind(keep$status)
    heads <- if (length(keep$heads)) rp_headline(unique(data.table::rbindlist(keep$heads))) else NULL
    gi <- if (!is.null(grid)) data.table::data.table(cell_id = grid$cell_id, fam_share = as.numeric(grid$fam_share), block = rp_cell_block(grid)) else NULL
    addg <- function(d) { if (is.null(gi)) d[, `:=`(fam_share = NA_real_, block = "all cells")] else d[gi, `:=`(fam_share = i.fam_share, block = i.block), on = "cell_id"]; d[is.na(block), block := "not in grid"]; d }
    verdict <- list()
    V <- function(rule, d, scope, verdict_col = "verdict", alpha = NA_real_, value = NA_real_, lo = NA_real_, hi = NA_real_, provisional = NA_integer_, detail = "") {
        if (is.null(d) || !nrow(d)) return(invisible())
        verdict[[length(verdict) + 1L]] <<- data.table::data.table(rule = rule, method_id = d$method_id, trait = d$trait, mode = d$mode, analysis = d$analysis, test = d$test, scope = scope,
            verdict = d[[verdict_col]], provisional = provisional, alpha = alpha, value = value, ci_lo = lo, ci_hi = hi, detail = detail)
    }
    # ---- pass rule 1: pooled over the cells of one trait x mode x relatives step; and no single corner
    pooled <- NULL; corner <- NULL
    if (!is.null(cal)) {
        cal <- addg(cal)
        pooled <- rp_judge(.rp_sum_cal(cal, c(K5, "fam_share", "alpha")), c(K5, "fam_share"), R)
        ncell <- cal[, .(n_cells = data.table::uniqueN(cell_id)), by = c(K5, "fam_share")]
        pooled <- merge(pooled, ncell, by = c(K5, "fam_share"))
        V("R1 false positives (pooled)", pooled, paste0("relatives step fam_share=", pooled$fam_share, "; ", pooled$n_cells, " cell(s)"), alpha = pooled$alpha_read, value = pooled$ratio, lo = pooled$ci_lo, hi = pooled$ci_hi, provisional = pooled$provisional,
          detail = ifelse(is.na(pooled$ratio_tail), "", sprintf("at %g: ratio %.2f, lower end %.2f", R$type1.alpha_tail, pooled$ratio_tail, pooled$ci_lo_tail)))
        corner <- rp_judge(cal, c("cell_id", K5), R)
        corner[, verdict := ifelse(is.na(ci_lo), "not_resolvable", ifelse(ci_lo > R$type1.corner_lo, "fail_corner", "pass"))]
        cw <- corner[, .(verdict = if (any(verdict == "fail_corner")) "fail_corner" else if (all(verdict == "not_resolvable")) "not_resolvable" else "pass",
                         value = if (all(is.na(ci_lo))) NA_real_ else max(ci_lo, na.rm = TRUE), detail = if (any(verdict == "fail_corner")) paste("cells:", .rp_cells_txt(cell_id[verdict == "fail_corner"])) else ""), by = K5]
        V("R1 false positives (no single corner)", cw, "every cell; value = the largest lower end of observed / expected", value = cw$value, detail = cw$detail)
    }
    ss_fwrite(if (is.null(pooled)) .rp_empty(c(K5, "fam_share", "alpha_read", "provisional", "n_tests", "n_reject", "ratio", "ci_lo", "ci_hi", "ratio_tail", "ci_lo_tail", "verdict", "n_cells")) else pooled, file.path(sdir, "pooled_type1.tsv"))
    # ---- scoreboard: method x block x trait, headline test
    sb <- NULL
    if (!is.null(cal) && !is.null(heads)) {
        h <- cal[heads, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL]
        # a tile FAILs only when its interval excludes the nominal rate AND n_null x alpha >= type1.fail_min_expected;
        # a would-be fail on fewer expected rejections is 'too_few_nulls' (tiny runs gave noise-level fails)
        sb <- rp_judge(.rp_sum_cal(h, c(K5, "block", "alpha")), c(K5, "block"), R, fail_min_expected = R$type1.fail_min_expected)
        sb <- merge(sb, h[, .(n_cells = data.table::uniqueN(cell_id)), by = c(K5, "block")], by = c(K5, "block"))
        data.table::setnames(sb, c("verdict", "alpha_read"), c("state", "alpha"))
        sb[, n_null_x_alpha := n_tests * alpha]
        sb <- sb[, c(K5, "block", "state", "alpha", "provisional", "ratio", "ci_lo", "ci_hi", "n_cells", "n_null_x_alpha"), with = FALSE]
    }
    # read-outs beside each tile, at readout.alpha, pooled over the block's cells: nominal power and directional power /
    # sign-error rate of the headline test that has estimates, power on shared vs focal (ancestry-specific) effects, and
    # the level-2 false-claim rate of the per-background claims
    if (!is.null(sb) && nrow(sb)) {
        dirk <- bind(keep$dir); patk <- bind(keep$pat); clmk <- bind(keep$clm)
        ro <- list()
        if (!is.null(pw) && !is.null(heads)) { x <- addg(pw[heads, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL][.rp_aeq(alpha, R$readout.alpha)])
            ro$pw <- x[, .(power = if (sum(n_tests) > 0) sum(n_reject) / sum(n_tests) else NA_real_), by = c(K5, "block")] }
        if (!is.null(dirk) && nrow(dirk)) { h <- rp_headline(unique(dirk[, .(method_id, trait, analysis, test)])); x <- addg(dirk[h, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL])
            ro$dir <- x[, .(dir_test = test[1], dir_power = if (sum(n_tests) > 0) sum(n_right) / sum(n_tests) else NA_real_, sign_error = if (sum(n_reject) > 0) sum(n_wrong) / sum(n_reject) else NA_real_), by = .(method_id, trait, mode, analysis, block)] }
        if (!is.null(patk) && nrow(patk) && !is.null(heads)) { x <- addg(patk[scope == "variant"][heads, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL])
            ro$pat <- x[, .(power_shared = if (sum(n_tests[pattern == "shared"]) > 0) sum(n_reject[pattern == "shared"]) / sum(n_tests[pattern == "shared"]) else NA_real_,
                            power_specific = if (sum(n_tests[pattern == "focal"]) > 0) sum(n_reject[pattern == "focal"]) / sum(n_tests[pattern == "focal"]) else NA_real_), by = c(K5, "block")] }
        if (!is.null(clmk) && nrow(clmk)) { x <- addg(clmk)
            ro$clm <- x[, .(n_claims = sum(n_claims), level2_false_claim = if (sum(n_claims) > 0) sum(n_false) / sum(n_claims) else NA_real_), by = .(method_id, trait, mode, analysis, block)] }
        for (cc in c("power", "dir_test", "dir_power", "sign_error", "power_shared", "power_specific", "n_claims", "level2_false_claim")) sb[, (cc) := if (cc == "dir_test") NA_character_ else NA_real_]
        if (!is.null(ro$pw)) sb[ro$pw, power := i.power, on = c(K5, "block")]
        if (!is.null(ro$dir)) sb[ro$dir, `:=`(dir_test = i.dir_test, dir_power = i.dir_power, sign_error = i.sign_error), on = c("method_id", "trait", "mode", "analysis", "block")]
        if (!is.null(ro$pat)) sb[ro$pat, `:=`(power_shared = i.power_shared, power_specific = i.power_specific), on = c(K5, "block")]
        if (!is.null(ro$clm)) sb[ro$clm, `:=`(n_claims = i.n_claims, level2_false_claim = i.level2_false_claim), on = c("method_id", "trait", "mode", "analysis", "block")]
    }
    if (!is.null(status)) {
        st <- addg(data.table::copy(status))
        st[, kind := ifelse(status == "ok", "ok", ifelse(status %in% c("not_applicable", "not_installed"), status, "failed"))]
        s2 <- st[, .(state = if (any(kind == "ok")) "ok" else if (any(kind == "not_installed")) "not_installed" else if (any(kind == "failed")) "failed" else "not_applicable", n_cells = data.table::uniqueN(cell_id)), by = .(method_id, trait, mode, analysis, block)]
        s2 <- s2[state != "ok" & !rp_is_sweep(method_id)]
        if (nrow(s2)) sb <- rbind(sb, s2[, .(method_id, trait, mode, analysis, test = "*", block, state, alpha = NA_real_, provisional = NA_integer_, ratio = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, n_cells, n_null_x_alpha = NA_real_)], fill = TRUE)
    }
    seen <- unique(c(if (!is.null(sb)) ss_base_method(sub("^[^@]*@", "", sb$method_id)), if (!is.null(sb)) ss_base_method(sb$method_id)))
    nr <- registry[!method_id %in% seen]
    if (nrow(nr)) sb <- rbind(sb, nr[, .(method_id, trait = "*", mode, analysis, test = "*", block = "*", state = "not_run", alpha = NA_real_, provisional = NA_integer_, ratio = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, n_cells = 0L, n_null_x_alpha = NA_real_)], fill = TRUE)
    sbc <- c(K5, "block", "state", "alpha", "provisional", "ratio", "ci_lo", "ci_hi", "n_cells", "n_null_x_alpha", "power", "dir_test", "dir_power", "sign_error", "power_shared", "power_specific", "n_claims", "level2_false_claim")
    if (!is.null(sb)) for (cc in setdiff(sbc, names(sb))) sb[, (cc) := NA]
    ss_fwrite(if (is.null(sb)) .rp_empty(sbc) else sb[order(method_id, trait, block), sbc, with = FALSE], file.path(sdir, "scoreboard.tsv"))
    # ---- pass rule 2: clean controls (reduction) and planted faults
    red <- list(); flt <- list()
    pa <- R$control.power_alpha
    for (i in seq_len(nrow(controls))) {
        ck <- controls[i]; if (ck$kind == "situation") next
        tr <- strsplit(ck$traits, ",", fixed = TRUE)[[1]]
        cells <- if (is.null(grid)) character(0) else rp_select_cells(grid, ck$cells)
        blank <- data.table::data.table(check_id = ck$check_id, method_id = "*", trait = "*", mode = "*", analysis = "*", test = "*")
        if (ck$kind == "reduction") {
            cols <- c("check_id", "feature", "method_id", "ref_method_id", "trait", "mode", "analysis", "test", "n_cells", "cells", "n_pairs", "share_small_diff", "max_abs_diff",
                      "alpha", "ratio", "ci_lo", "ci_hi", "type1", "power", "power_ref", "power_diff", "verdict")
            fill <- function(v) { b <- data.table::copy(blank); for (cc in setdiff(cols, names(b))) data.table::set(b, j = cc, value = NA); b[, `:=`(feature = ck$feature, verdict = v, n_cells = length(cells), cells = .rp_cells_txt(cells))]; b[, cols, with = FALSE] }
            if (is.null(grid)) { red[[i]] <- fill("no_grid"); next }
            if (!length(cells)) { red[[i]] <- fill("no_cell"); next }
            p <- if (is.null(paired)) NULL else paired[cell_id %in% cells & set == "null" & trait %in% tr & grepl(ck$method_regex, method_id)]
            if (is.null(p) || !nrow(p)) { red[[i]] <- fill("not_run"); next }
            p <- p[, .(n_cells = data.table::uniqueN(cell_id), cells = .rp_cells_txt(cell_id), n_pairs = sum(n_pairs), share_small_diff = sum(n_le) / sum(n_pairs), max_abs_diff = max(max_abs_diff)), by = c(K5, "ref_method_id")]
            j <- rp_judge(.rp_sum_cal(cal[cell_id %in% cells], c(K5, "alpha")), K5, R)
            p <- merge(p, j[, .(method_id, trait, mode, analysis, test, alpha = alpha_read, ratio, ci_lo, ci_hi, type1 = verdict)], by = K5, all.x = TRUE)
            pp <- if (is.null(pw)) NULL else pw[cell_id %in% cells & .rp_aeq(alpha, pa), .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = K5]
            if (!is.null(pp) && nrow(pp)) {
                p[pp, `:=`(power = i.n_reject / i.n_tests, pn = i.n_tests), on = K5]
                p[pp, `:=`(power_ref = i.n_reject / i.n_tests), on = c(ref_method_id = "method_id", "trait", "mode", "analysis", "test")]
            } else p[, `:=`(power = NA_real_, pn = NA_real_, power_ref = NA_real_)]
            p[, power_diff := ifelse(!is.na(pn) & pn >= R$control.power_min_tests, power - power_ref, NA_real_)]
            p[, verdict := ifelse(share_small_diff < 0.5, "fail_changes_p", ifelse(!is.na(type1) & type1 %in% c("fail_inflated", "fail_conservative"), type1,
                           ifelse(!is.na(power_diff) & abs(power_diff) > R$control.power_diff, "fail_power", "pass")))]
            p[, `:=`(check_id = ck$check_id, feature = ck$feature)]
            red[[i]] <- p[, cols, with = FALSE]
        } else {
            cols <- c("check_id", "method_id", "trait", "mode", "analysis", "test", "n_cells", "cells", "alpha", "provisional", "ratio", "ci_lo", "ci_hi", "verdict")
            fill <- function(v) { b <- data.table::copy(blank); for (cc in setdiff(cols, names(b))) data.table::set(b, j = cc, value = NA); b[, `:=`(verdict = v, n_cells = length(cells), cells = .rp_cells_txt(cells))]; b[, cols, with = FALSE] }
            if (is.null(grid)) { flt[[i]] <- fill("no_grid"); next }
            if (!length(cells)) { flt[[i]] <- fill("no_cell"); next }
            cc <- if (is.null(cal)) NULL else cal[cell_id %in% cells & trait %in% tr & grepl(ck$method_regex, method_id)]
            if (is.null(cc) || !nrow(cc)) { flt[[i]] <- fill("not_run"); next }
            j <- rp_judge(.rp_sum_cal(cc, c(K5, "alpha")), K5, R)
            j <- merge(j, cc[, .(n_cells = data.table::uniqueN(cell_id), cells = .rp_cells_txt(cell_id)), by = K5], by = K5)
            j[, `:=`(check_id = ck$check_id, alpha = alpha_read, verdict = ifelse(verdict == "not_resolvable", "not_resolvable", ifelse(verdict == "pass", "fault_not_detected", "fault_detected")))]
            flt[[i]] <- j[, cols, with = FALSE]
        }
    }
    red <- bind(red[!vapply(red, is.null, NA)]); flt <- bind(flt[!vapply(flt, is.null, NA)])
    ss_fwrite(if (is.null(red)) .rp_empty(c("check_id", "verdict")) else red, file.path(sdir, "reduction.tsv"))
    ss_fwrite(if (is.null(flt)) .rp_empty(c("check_id", "verdict")) else flt, file.path(sdir, "fault.tsv"))
    if (!is.null(red)) V("R2 clean control", red, paste0(red$check_id, "; cells: ", red$cells), alpha = red$alpha, value = red$share_small_diff,
                         detail = sprintf("share of null tests with |difference in -log10 p| <= %g (must be >= 0.5); type I %s; power difference %s", R$control.median_abs_dlog10p, red$type1, ifelse(is.na(red$power_diff), "not read", sprintf("%+.3f", red$power_diff))))
    if (!is.null(flt)) V("R2 planted fault", flt, paste0(flt$check_id, "; cells: ", flt$cells), alpha = flt$alpha, value = flt$ratio, lo = flt$ci_lo, hi = flt$ci_hi, provisional = flt$provisional,
                         detail = "the method is MEANT to fail here: fault_detected is the good outcome")
    # ---- pass rule 3: the cutoff of every automatic rule
    cc <- NULL
    ct <- bind(keep$cut)
    ccols <- c(K5, "rule", "cutoff", "alpha", "obs_below", "exp_below", "ratio_below", "lo_below", "hi_below", "obs_above", "exp_above", "ratio_above", "lo_above", "hi_above", "step", "overlap", "both_forms_n", "both_forms_share", "verdict")
    if (!is.null(ct)) {
        ct <- ct[, c(list(cutoff = cutoff[1]), lapply(.SD, sum)), by = c(K5, "rule"), .SDcols = setdiff(names(ct), c(K5, "rule", "cutoff"))]
        b <- rp_ci(ct$obs_below, ct$n_all); a <- rp_ci(ct$obs_above, ct$n_all)
        ct[, `:=`(alpha = NA_real_, ratio_below = obs_below / exp_below, lo_below = b$lo * n_all / exp_below, hi_below = b$hi * n_all / exp_below,
                  ratio_above = obs_above / exp_above, lo_above = a$lo * n_all / exp_above, hi_above = a$hi * n_all / exp_above,
                  both_forms_n = n_both_forms, both_forms_share = ifelse(n_both_forms > 0, get(paste0("bf_le_", R$cutoff.both_forms_dlog10p)) / n_both_forms, NA_real_))]
        cc <- ct
    }
    rl <- bind(keep$rules)
    if (!is.null(rl) && nrow(rl)) {
        rl <- rl[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = c(K5, "rule", "band", "alpha")]
        w <- data.table::dcast(rl, method_id + trait + mode + analysis + test + rule + alpha ~ band, value.var = c("n_tests", "n_reject"), fill = 0)
        for (cn in c("n_tests_just_below", "n_tests_just_above", "n_reject_just_below", "n_reject_just_above")) if (!cn %in% names(w)) w[, (cn) := 0]
        w <- w[alpha >= 1e-3 - 1e-12 & pmin(n_tests_just_below, n_tests_just_above) * alpha >= R$min_expected]
        cut <- rp_cutoffs(unique(rl$method_id))
        if (nrow(w)) {
            w <- w[w[, .I[which.min(alpha)], by = c(K5, "rule")]$V1]
            b <- rp_ci(w$n_reject_just_below, w$n_tests_just_below); a <- rp_ci(w$n_reject_just_above, w$n_tests_just_above)
            w[, `:=`(cutoff = cut$firth_events[match(method_id, cut$method_id)], obs_below = n_reject_just_below, exp_below = n_tests_just_below * alpha, obs_above = n_reject_just_above, exp_above = n_tests_just_above * alpha)]
            w[, `:=`(ratio_below = obs_below / exp_below, lo_below = b$lo / alpha, hi_below = b$hi / alpha, ratio_above = obs_above / exp_above, lo_above = a$lo / alpha, hi_above = a$hi / alpha, both_forms_n = NA_real_, both_forms_share = NA_real_)]
            cc <- rbind(cc, w, fill = TRUE)
        }
        un <- unique(rl[, c(K5, "rule"), with = FALSE])[!w, on = c(K5, "rule")]
        if (nrow(un)) cc <- rbind(cc, un[, cutoff := cut$firth_events[match(method_id, cut$method_id)]], fill = TRUE)
    }
    if (!is.null(cc)) {
        cc[, `:=`(step = ratio_above / ratio_below, overlap = as.integer(lo_above <= hi_below & lo_below <= hi_above))]
        cc[, verdict := ifelse(is.na(exp_below) | pmin(exp_below, exp_above) < R$min_expected, "not_resolvable",
                        ifelse(is.finite(step) & (step < R$cutoff.step_lo | step > R$cutoff.step_hi) & overlap == 0L, "fail_step",
                        ifelse(!is.na(both_forms_share) & both_forms_share < 0.5, "fail_both_forms", "pass")))]
        cc <- cc[, ccols, with = FALSE][order(method_id, trait, rule)]
        V("R3 rule cutoff", cc, paste0(cc$rule, " at cutoff ", cc$cutoff), value = cc$step,
          detail = sprintf("observed / expected just below %.2f [%.2f, %.2f], just above %.2f [%.2f, %.2f]%s", cc$ratio_below, cc$lo_below, cc$hi_below, cc$ratio_above, cc$lo_above, cc$hi_above,
                           ifelse(is.na(cc$both_forms_share), "", sprintf("; both forms agree (|difference in -log10 p| <= %g) in %.0f %% of %d tests just past the cutoff", R$cutoff.both_forms_dlog10p, 100 * cc$both_forms_share, as.integer(cc$both_forms_n)))))
    }
    ss_fwrite(if (is.null(cc)) .rp_empty(ccols) else cc, file.path(sdir, "cutoff_check.tsv"))
    # ---- pass rule 4: coverage of the effect estimates
    ef <- bind(keep$eff)
    if (!is.null(ef) && nrow(ef)) {
        ef <- ef[, .(n_est = sum(n_est), coverage = sum(n_cover) / sum(n_est)), by = K5]
        ef[, verdict := ifelse(n_est < R$effect.min_n, "not_resolvable", ifelse(coverage < R$effect.coverage_lo, "fail_undercover", ifelse(coverage > R$effect.coverage_hi, "fail_overcover", "pass")))]
        V("R4 effect-size coverage", ef, paste0("all cells; ", ef$n_est, " estimates"), value = ef$coverage, detail = sprintf("coverage of the 95 %% interval must lie in %g-%g", R$effect.coverage_lo, R$effect.coverage_hi))
    }
    vd <- if (length(verdict)) data.table::rbindlist(verdict) else .rp_empty(c("rule", "method_id", "trait", "mode", "analysis", "test", "scope", "verdict", "provisional", "alpha", "value", "ci_lo", "ci_hi", "detail"))
    if (nrow(vd)) vd <- vd[order(method_id, trait, mode, analysis, test, rule)]
    ss_fwrite(vd, file.path(sdir, "verdict.tsv"))
    # ---- pass rule 5: rank the engine versions (nothing is chosen here: the owner decides)
    chc <- c("feature", "n_pass", "n_fail", "n_not_resolvable", "failed_rules", "traits_modes_seen", "mean_power", "n_power_cells", "candidate", "rank", "tied_with_best")
    ch <- NULL
    if (nrow(vd) && any(!is.na(rp_feature(vd$method_id)) & !grepl("[@#]", vd$method_id))) {
        e <- vd[!grepl("@", method_id) & !rp_is_sweep(method_id) & !is.na(rp_feature(method_id)) & !grepl("planted fault", rule)]
        e[, feature := rp_feature(method_id)]
        ch <- e[, .(n_pass = sum(verdict == "pass"), n_fail = sum(grepl("^fail", verdict)), n_not_resolvable = sum(verdict %in% c("not_resolvable", "no_cell", "no_grid", "not_run")),
                    failed_rules = paste(sort(unique(sub(" .*$", "", rule[grepl("^fail", verdict)]))), collapse = ","), traits_modes_seen = data.table::uniqueN(paste(trait, mode))), by = feature]
        clean <- if (is.null(grid) || !"clean.melded" %in% controls$check_id) character(0) else rp_select_cells(grid, controls$cells[controls$check_id == "clean.melded"])
        if (!is.null(pw) && !is.null(heads)) {
            ph <- pw[heads, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL][.rp_aeq(alpha, R$choice.power_alpha) & analysis %in% c("mega", "la") & !cell_id %in% clean & !grepl("@", method_id) & !is.na(rp_feature(method_id))]
            if (nrow(ph)) { ph[, feature := rp_feature(method_id)]
                mp <- ph[n_tests > 0, .(mean_power = mean(n_reject / n_tests), n_power_cells = data.table::uniqueN(cell_id)), by = feature]
                ch <- merge(ch, mp, by = "feature", all.x = TRUE) }
        }
        if (!"mean_power" %in% names(ch)) ch[, `:=`(mean_power = NA_real_, n_power_cells = 0L)]
        ch[, candidate := as.integer(feature != "double" & n_fail == 0 & n_pass > 0)]
        ch[, rank := NA_integer_]; ch[candidate == 1L & !is.na(mean_power), rank := data.table::frank(-mean_power, ties.method = "min")]
        best <- suppressWarnings(max(ch$mean_power[ch$candidate == 1L], na.rm = TRUE))
        ch[, tied_with_best := as.integer(candidate == 1L & !is.na(mean_power) & mean_power >= best - R$choice.power_tie)]
        ch <- ch[order(-candidate, rank, feature), chc, with = FALSE]
    }
    ss_fwrite(if (is.null(ch)) .rp_empty(chc) else ch, file.path(sdir, "choice.tsv"))
    # ---- memory (when the chain's task records carry it), and what was used
    mem <- .rp_memory(run_dir); ss_fwrite(mem, file.path(sdir, "memory.tsv"))
    rf <- Sys.glob(file.path(run_dir, "results", "c*", "b*", "*.results.tsv*"))
    first <- if (length(rf)) min(file.mtime(rf)) else NA
    rm <- file.mtime(attr(R, "path"))
    ss_write_kv(list(written = format(Sys.time(), "%F %T"), pass_rules_path = attr(R, "path"), pass_rules_md5 = attr(R, "md5"), pass_rules_mtime = format(rm, "%F %T"),
                     first_result_mtime = if (is.na(first)) "none" else format(first, "%F %T"),
                     pass_rules_before_results = if (is.na(first)) "no results yet" else if (rm <= first) "yes" else "no",
                     grid = if (is.null(grid)) "missing" else paste(nrow(grid), "cells"), cells_summarised = length(cdirs), result_tables = length(rf),
                     interval = R$type1.interval, bin_width_log10p = RP_BIN_W,
                     effect_truth = { b <- bind(keep$basis); if (is.null(b) || !nrow(b)) "no truth read" else paste(sort(unique(b$truth_column)), collapse = "; ") },
                     readout_alpha = R$readout.alpha, claims_level2_alpha = R$claims.level2_alpha), file.path(sdir, "summary_info.tsv"))
    ss_fwrite(attr(R, "table"), file.path(sdir, "pass_rules.used.tsv")); ss_fwrite(controls, file.path(sdir, "controls.used.tsv"))
    sdir
}
# peak memory per stage x method group from record/tasks/<stage>/<task_key>.tsv (key, value): any key that names a
# resident-set or memory figure. An empty table when the chain did not record one.
.rp_memory <- function(run_dir) {
    cols <- c("stage", "method_group", "key", "n_tasks", "median", "max")
    fs <- Sys.glob(file.path(run_dir, "record", "tasks", "*", "*.tsv"))
    if (!length(fs)) return(.rp_empty(cols))
    d <- data.table::rbindlist(lapply(fs, function(f) { x <- tryCatch(ss_read_kv(f), error = function(e) NULL); if (is.null(x)) return(NULL)
        k <- grep("rss|mem", names(x), ignore.case = TRUE, value = TRUE); if (!length(k)) return(NULL)
        p <- strsplit(sub("\\.tsv$", "", basename(f)), ".", fixed = TRUE)[[1]]
        data.table::data.table(stage = basename(dirname(f)), method_group = if (length(p) >= 3) p[3] else "-", key_ = k, value = suppressWarnings(as.numeric(unlist(x[k])))) }))   # key_: "key =" is data.table()'s own sort-key argument
    if (!nrow(d)) return(.rp_empty(cols))
    data.table::setnames(d, "key_", "key")
    d[!is.na(value), .(n_tasks = .N, median = stats::median(value), max = max(value)), by = .(stage, method_group, key)]
}
# rp_summarise(run_dir, ...): the whole stage. cells = NULL: every cell that has results or is in the grid.
rp_summarise <- function(run_dir, cells = NULL, merge = TRUE, workers = 1L, force = FALSE, pass_rules = NULL, controls = NULL, chunk_rows = 2e6) {
    if (!dir.exists(run_dir)) ss_stop("run directory not found: ", run_dir)
    snap <- file.path(run_dir, "code", "simstudy", "report")
    pick <- function(given, name) if (!is.null(given) && nzchar(given)) given else if (file.exists(file.path(snap, name))) file.path(snap, name) else file.path(RP_DIR, name)
    R <- rp_read_rules(pick(pass_rules, "pass_rules.tsv")); ctl <- rp_read_controls(pick(controls, "controls.tsv"))
    grid <- rp_grid(run_dir); sweeps <- ss_sweeps()
    all_cells <- sort(unique(c(basename(Sys.glob(file.path(run_dir, "results", "c*"))), if (!is.null(grid)) grid$cell_id)))
    if (!is.null(cells)) { bad <- setdiff(cells, all_cells); if (length(bad)) ss_stop("cell(s) neither in the grid nor in results/: ", paste(bad, collapse = ", ")) } else cells <- all_cells
    todo <- cells[vapply(cells, function(cl) { dn <- file.path(run_dir, "summary", "cells", cl, "_DONE"); if (force || !file.exists(dn)) return(TRUE)
        src <- c(Sys.glob(file.path(run_dir, "results", cl, "b*", "*.tsv*")), attr(R, "path")); any(file.mtime(src) > file.mtime(dn)) }, NA)]
    ss_log("summarise: ", length(cells), " cell(s), ", length(todo), " to do, ", length(cells) - length(todo), " already summarised; rules ", attr(R, "path"))
    one <- function(cl) tryCatch({ rp_summarise_cell(run_dir, cl, R, sweeps, grid, chunk_rows); "" }, error = function(e) conditionMessage(e))
    res <- if (workers > 1L && length(todo) > 1L) parallel::mclapply(todo, one, mc.cores = workers, mc.preschedule = FALSE) else lapply(todo, one)
    bad <- vapply(res, function(x) !is.character(x) || nzchar(x), NA)
    if (any(bad)) ss_stop("summarise failed for ", sum(bad), " cell(s): ", paste(sprintf("%s (%s)", todo[bad], vapply(res[bad], function(x) as.character(x)[1], "")), collapse = "; "))
    if (merge) { rp_merge(run_dir, R, ctl, grid); ss_log("summarise: study tables written to ", file.path(run_dir, "summary")) }
    invisible(file.path(run_dir, "summary"))
}
