#!/usr/bin/env Rscript
# ============================================================================
# simstudy/report/plots.R: the figures of the simulation study, from <run>/summary/ (INTERFACES.md section 4)
# ============================================================================
#   Rscript simstudy/report/plots.R --run_dir <run> [--traits quant,tte] [--qq_cells c00001,c00007] [--alpha_power 1e-4]
# Reads only <run>/summary/ and <run>/grid.tsv (run summarise.R first). Writes <run>/plots/<name>.png and .pdf, and
# <run>/plots/plots.tsv (one row per figure drawn, and one per figure NOT drawn with the reason; report.R reads it).
#   power_vs_<factor>__<trait>__<mode>     power against each stepped factor: at the nominal level, and at matched type I error
#                                          (the method's own empirical critical value); hollow point = inflated in that cell
#   type1_vs_<factor>__<trait>__<mode>     observed / expected false positives, with the acceptance band of pass rule 1
#   power_vs_<factor>__overview, type1_vs_<factor>__overview    the same, every trait x mode on one page
#   qq__<cell_id>__<trait>__<mode>         QQ plot of the null variants (centre and special cells, or --qq_cells)
#   feature_ladder__<trait>__<mode>        base -> each single feature -> melded -> stacked, without / with the situation
#   ladder__<trait>__<mode>__<factor>      the correction ladder against a situation's factor (or n): false positives and
#                                          power, one coloured line per rung (labels from lib/rungs.tsv or --rungs), add-ons dashed
#   rule_sweep__<rule>__<trait>            false positives and power against each automatic rule's cutoff
#   meta_layer__<trait>                    fixed effect, RE2, MR-MEGA, mega, mega + heterogeneity, RE2 on mega: power vs effect pattern, type I beside it
#   runtime__<trait>                       seconds per 1,000 tests
#   scoreboard                             method x block: pass / fail / not applicable / not installed
# Colours follow the method, never its rank; every series also has its own point shape; the legend names it.
# Lines in the power and type I curves: engine base, engine melded, the stacked negative control, today's engine, and
# every comparator; mode A shows the pooled (mega) analysis as a solid line and "strata, then fixed-effect meta" dashed.
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..")); source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "report_lib.R"))
suppressPackageStartupMessages({ library(optparse); library(ggplot2) })
opt <- ss_parse_args(list(
    make_option("--run_dir", type = "character", help = "the run directory (with summary/)"),
    make_option("--traits", type = "character", default = "", help = "traits to draw, comma-separated [all in the summaries]"),
    make_option("--qq_cells", type = "character", default = "", help = "cells for QQ plots [the centre and every special cell]"),
    make_option("--alpha_power", type = "double", default = NA_real_, help = "level of the power curves [plot.alpha_power of the pass rules]"),
    make_option("--kinds", type = "character", default = "", help = "only these figure kinds, comma-separated (power_vs, type1_vs, qq, feature_ladder, ladder, rule_sweep, meta_layer, runtime, scoreboard)"),
    make_option("--rungs", type = "character", default = "", help = "labels and order of the engine's correction rungs: a rungs.tsv (engine layout feature, rung, label, kind, or feature_set, label, order, kind); 'none' = the method-id words [simstudy/lib/rungs.tsv when present, else the method-id words]"),
    make_option("--width", type = "double", default = 10, help = "figure width in inches [10]"),
    make_option("--height", type = "double", default = 6.2, help = "figure height in inches [6.2]"),
    make_option("--dpi", type = "integer", default = 150L, help = "PNG resolution [150]")),
    "Figures of the simulation study (PNG and PDF) from the summary tables.", required = "run_dir")
run <- opt$run_dir; sdir <- file.path(run, "summary"); pdir <- file.path(run, "plots")
if (!file.exists(file.path(sdir, "summary_info.tsv"))) ss_stop("no summaries in ", sdir, ": run summarise.R --run_dir ", run, " first")
dir.create(file.path(pdir, "data"), recursive = TRUE, showWarnings = FALSE)
R <- rp_read_rules(file.path(sdir, "pass_rules.used.tsv")); controls <- rp_read_controls(file.path(sdir, "controls.used.tsv"))
grid <- rp_grid(run); gf <- ss_grid_factors(); sweeps <- ss_sweeps()
a_pow <- if (is.na(opt$alpha_power)) R$plot.alpha_power else opt$alpha_power
if (!any(.rp_aeq(a_pow, SS_ALPHAS))) ss_stop("--alpha_power must be one of ", paste(SS_ALPHAS, collapse = ", "))
kinds_all <- c("power_vs", "type1_vs", "qq", "feature_ladder", "ladder", "rule_sweep", "meta_layer", "runtime", "scoreboard")
rungs_path <- if (identical(opt$rungs, "none")) "" else if (nzchar(opt$rungs)) opt$rungs else if (file.exists(RP_RUNGS_DEFAULT)) RP_RUNGS_DEFAULT else ""
if (nzchar(rungs_path) && !file.exists(rungs_path)) ss_stop("--rungs: file not found: ", rungs_path)
rungs <- if (nzchar(rungs_path)) rp_read_rungs(rungs_path) else NULL
kinds <- if (nzchar(opt$kinds)) strsplit(opt$kinds, ",", fixed = TRUE)[[1]] else kinds_all
if (length(setdiff(kinds, kinds_all))) ss_stop("unknown --kinds: ", paste(setdiff(kinds, kinds_all), collapse = ", "))
rd <- function(nm) data.table::fread(file.path(sdir, nm), sep = "\t", header = TRUE, na.strings = "NA", quote = "",
                                     colClasses = list(character = c("cell_id", "method_id", "trait", "mode", "analysis", "test")))
cal <- rd("calibration.tsv"); pw <- rd("power.tsv"); pm <- rd("power_matched.tsv")
traits <- if (nzchar(opt$traits)) strsplit(opt$traits, ",", fixed = TRUE)[[1]] else intersect(names(SS_TRAITS), unique(c(cal$trait, pw$trait)))
TRAIT_NAME <- c(quant = "Quantitative", mrd = "MRD-like quantitative", binary = "Binary", tte = "Time to event")
MODE_NAME <- c(A = "Mode A: traditional (strata + meta, or mega)", B = "Mode B: local-ancestry aware")

# ---- who is who: label, colour and shape follow the method -------------------------------------------------------------------
CMP_NAME <- c(regenie = "REGENIE", saige = "SAIGE", gate = "GATE", spacox = "SPACox", gwasurvivr = "gwasurvivr", plink2 = "PLINK 2 (no relatedness term)", genesis = "GENESIS",
              gmmat = "GMMAT", fastgwa = "fastGWA", bolt = "BOLT-LMM", tractor = "Tractor (no relatedness term)", tractormix = "Tractor-Mix", felix = "FELIX")
FEAT_NAME <- c(base = "Engine: base (no correction)", spa = "Engine: + saddlepoint", spamix = "Engine: + SPAmix part", spamixlocal = "Engine: + SPAmix-local part", spagrm = "Engine: + SPAGRM part",
               gatevar = "Engine: + GATE variance", groupvar = "Engine: + group variance", firth = "Engine: + Firth", acat = "Engine: + Cauchy combination", robust = "Engine: + sandwich (robust) variance", lagakos = "Engine: Lagakos score (test option)",
               melded = "Engine: melded (one integrated correction)", double = "Engine: stacked twice (negative control)")
# categorical slots of the validated palette (blue, orange, aqua, yellow, magenta, green, violet); the engine is black / grey;
# the negative control red. Methods that can share a panel never share a colour.
WHO_COL <- c("eng.base" = "#7a7a7a", "eng.melded" = "#111111", "eng.double" = "#dc3c3d", "eng.acat" = "#008a17", today = "#b0892f",
             regenie = "#257de0", saige = "#f47230", genesis = "#00b894", gmmat = "#f2a600", fastgwa = "#ee7fac", bolt = "#008a17", plink2 = "#6a4ce2",
             gate = "#f47230", spacox = "#00b894", gwasurvivr = "#6a4ce2", tractor = "#6a4ce2", tractormix = "#00b894", felix = "#f47230")
# Colours repeat across methods that never share a panel, but the overview pages put every trait and mode under ONE
# legend, so the shape alone must tell them apart: no two methods share a shape.
WHO_SHAPE <- c("eng.base" = 16, "eng.melded" = 15, "eng.double" = 4, "eng.acat" = 18, today = 8, regenie = 17, saige = 25, genesis = 23, gmmat = 22, fastgwa = 24, bolt = 3, plink2 = 6,
               gate = 14, spacox = 12, gwasurvivr = 11, tractor = 9, tractormix = 10, felix = 13)
who_of <- function(id) { core <- sub("#.*$", "", sub("^[^@]*@", "", id))
    ifelse(grepl("^eng\\.", core), paste0("eng.", rp_feature(core)), ifelse(grepl("^cmp\\.", core), sub("^cmp\\.([a-z0-9]+)\\..*$", "\\1", core), ifelse(core == "ref.today.la", "today", core))) }
label_of <- function(id) { w <- who_of(id); core <- sub("^[^@]*@", "", id)
    base <- ifelse(grepl("^eng\\.", w), FEAT_NAME[sub("^eng\\.", "", w)], ifelse(w %in% names(CMP_NAME), CMP_NAME[w], ifelse(w == "today", "Engine as of today (unchanged)", core)))
    base <- ifelse(is.na(base), core, base)
    ifelse(grepl("@", id, fixed = TRUE), paste0(base, " (strata + meta)"), base) }
# the series of the curves: mode A = pooled analysis (total) + strata-then-meta (fe); mode B = the local-ancestry analysis
curve_series <- function(d, mode) {
    d <- d[!rp_is_sweep(method_id)]
    f <- rp_feature(d$method_id); keepf <- is.na(f) | f %in% c("base", "melded", "double", if (mode == "B") "acat")
    d <- d[keepf]
    if (mode == "A") d <- d[(analysis == "mega" & test == "total" & !grepl("@", method_id)) | (analysis == "meta" & test == "fe")]
    else { d <- d[analysis == "la"]; f <- rp_feature(d$method_id)
        h <- rp_headline(d[!(test %in% c("total", "shared", "het"))]); if (nrow(h)) h[rp_feature(method_id) %in% "acat", test := "acat"]
        d <- d[h, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL] }
    d[, `:=`(who = who_of(method_id), series = label_of(method_id), route = ifelse(grepl("@", method_id, fixed = TRUE), "meta", "direct"))]
    d
}
scales_for <- function(d) { u <- unique(d[, .(series, who, route)])[order(!grepl("^eng|today", who), series)]
    col <- WHO_COL[u$who]; col[is.na(col)] <- "#444444"; shp <- WHO_SHAPE[u$who]; shp[is.na(shp)] <- 1
    list(breaks = u$series, col = setNames(unname(col), u$series), shape = setNames(unname(shp), u$series), lty = setNames(ifelse(u$route == "meta", "22", "solid"), u$series)) }
th <- theme_bw(base_size = 13) + theme(legend.position = "bottom", legend.title = element_blank(), panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec"),
                                       strip.background = element_rect(fill = "#f3f3f3", colour = NA), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 14),
                                       plot.subtitle = element_text(colour = "#555555", size = 10.5), plot.caption = element_text(colour = "#555555", size = 9, hjust = 0), legend.key.width = grid::unit(1.6, "lines"),
                                       plot.title.position = "plot", plot.caption.position = "plot")   # titles wrap to the figure, not the panel (long row labels pushed them off the edge)
manifest <- list()
wrap <- function(s, w) if (is.null(s)) NULL else paste(strwrap(s, w), collapse = "\n")
save_plot <- function(p, name, kind, trait = "", mode = "", factor = "", cell = "", n_series = NA_integer_, note = "", w = opt$width, h = opt$height, data = NULL) {
    if (!is.null(data)) ss_fwrite(data, file.path(pdir, "data", paste0(name, ".tsv")))      # the numbers behind the figure: report.R reads them
    p$labels$subtitle <- wrap(p$labels$subtitle, round(w * 12)); p$labels$caption <- wrap(p$labels$caption, round(w * 12)); p$labels$title <- wrap(p$labels$title, round(w * 9.5))
    for (ext in c("png", "pdf")) { f <- file.path(pdir, paste0(name, ".", ext)); tmp <- file.path(pdir, paste0(".tmp", Sys.getpid(), ".", name, ".", ext))
        suppressMessages(suppressWarnings(ggsave(tmp, p, width = w, height = h, dpi = opt$dpi, device = ext))); if (!file.rename(tmp, f)) ss_stop("could not write ", f) }
    manifest[[length(manifest) + 1L]] <<- data.table::data.table(file = paste0(name, ".png"), kind = kind, trait = trait, mode = mode, factor = factor, cell_id = cell, drawn = 1L, n_series = n_series, note = note)
}
skip_plot <- function(name, kind, why, trait = "", mode = "", factor = "", cell = "") { ss_log("not drawn: ", name, " (", why, ")")
    manifest[[length(manifest) + 1L]] <<- data.table::data.table(file = paste0(name, ".png"), kind = kind, trait = trait, mode = mode, factor = factor, cell_id = cell, drawn = 0L, n_series = 0L, note = why) }
series_guides <- function(sc, n) list(scale_colour_manual(values = sc$col, breaks = sc$breaks), scale_shape_manual(values = sc$shape, breaks = sc$breaks), scale_linetype_manual(values = sc$lty, breaks = sc$breaks),
                                      guides(colour = guide_legend(ncol = if (n > 4) 2 else 1, byrow = TRUE)))
# x axis of a factor: its steps in the order of grid_factors.tsv (numbers sorted), as an ordered factor
x_of <- function(fac, values) { st <- ss_factor_steps(gf, fac); v <- as.character(values); lev <- unique(c(st, v)); n <- suppressWarnings(as.numeric(lev))
    if (!anyNA(n)) lev <- lev[order(n)]; lev <- lev[vapply(lev, function(l) any(.same(l, v)), NA)]; factor(vapply(v, function(x) lev[which(.same(lev, x))[1]], ""), levels = lev) }
.same <- function(a, b) { na <- suppressWarnings(as.numeric(a)); nb <- suppressWarnings(as.numeric(b)); ifelse(!is.na(na) & !is.na(nb), abs(na - nb) < 1e-9, a == b) }
fmt_a <- function(a) vapply(a, function(z) format(z, scientific = z < 1e-3, digits = 2), "")
factor_cells <- function(fac) grid[design == "centre" | (design == "oat" & stepped == fac), .(cell_id, x = x_of(fac, get(fac)))]
stepped <- if (is.null(grid)) character(0) else setdiff(unique(grid$stepped[grid$design == "oat"]), "none")
# inflated in a cell = the replicate-aware interval lies above nominal at the level that cell is read at
flagged <- cal[!rp_is_sweep(method_id)][, ar := rp_read_alpha(max(n_tests), R$type1.alpha_main, R$min_expected), by = .(cell_id, method_id, trait, analysis, stratum, test)][.rp_aeq(alpha, ar) & flag_rep == "above", .(bad = 1L), by = .(cell_id, method_id, trait, analysis, test)]
# a false-positive ratio far above the band is drawn at the top of the panel with its value written beside it
CLAMP <- 4
clamp <- function(d) { d[, `:=`(lab = ifelse(!is.na(y) & y > CLAMP & grepl("^False", panel), sprintf("%.0fx", y), ""), fp = grepl("^False", panel))]
    d[fp == TRUE, `:=`(y = pmin(y, CLAMP), lo = pmin(lo, CLAMP), hi = pmin(hi, CLAMP))]; d }
clamp_note <- sprintf(" Ratios above %g are drawn at %g with the value written beside the point.", CLAMP, CLAMP)

# ---- power and type I error against every stepped factor ----------------------------------------------------------------------
if (is.null(grid) && any(c("power_vs", "type1_vs") %in% kinds)) skip_plot("power_vs_*", "power_vs", "the run has no grid.tsv, so there is no factor to draw against")
power_data <- function(fac, tr, md) {
    fc <- factor_cells(fac)
    a <- curve_series(pw[trait == tr & mode == md & cell_id %in% fc$cell_id & .rp_aeq(alpha, a_pow)], md)
    if (!nrow(a)) return(NULL)
    a <- a[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = .(cell_id, method_id, trait, analysis, test, series, who, route)]
    ci <- rp_ci(a$n_reject, a$n_tests); a[, `:=`(power = n_reject / n_tests, lo = ci$lo, hi = ci$hi, panel = paste0("Power at ", fmt_a(a_pow), " (nominal)"))]
    m <- curve_series(pm[trait == tr & mode == md & cell_id %in% fc$cell_id], md)
    if (nrow(m)) { am <- m[, .N, by = alpha][N == max(N)][, min(alpha)]; m <- m[.rp_aeq(alpha, am)]
        m <- m[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = .(cell_id, method_id, trait, analysis, test, series, who, route)]
        ci <- rp_ci(round(m$n_reject), m$n_tests); m[, `:=`(power = n_reject / n_tests, lo = ci$lo, hi = ci$hi, panel = paste0("Power at matched type I error ", fmt_a(am), " (own null)"))]
        a <- rbind(a, m) }
    a[flagged, bad := i.bad, on = c("cell_id", "method_id", "trait", "analysis", "test")]; a[is.na(bad), bad := 0L]
    a[fc, x := i.x, on = "cell_id"]; a[, trait_mode := paste0(TRAIT_NAME[trait], "\n", if (md == "A") "mode A" else "mode B")]
    a
}
type1_data <- function(fac, tr, md) {
    fc <- factor_cells(fac)
    a <- curve_series(cal[trait == tr & mode == md & cell_id %in% fc$cell_id], md)
    if (!nrow(a)) return(NULL)
    a <- .rp_sum_cal(a, c("cell_id", "method_id", "trait", "analysis", "test", "series", "who", "route", "alpha"))
    # the second level: the smallest one resolvable in at least one cell (each point is still kept only where it is
    # resolvable, below); taken from the smallest cell, one small cell hid the whole curve
    a2 <- rp_read_alpha(max(a$n_tests), R$type1.alpha_main, R$min_expected)
    lv <- unique(c(R$plot.alpha_type1, a2)); lv <- lv[!is.na(lv)]
    a <- a[vapply(alpha, function(z) any(.rp_aeq(z, lv)), NA) & n_tests * alpha >= R$min_expected]
    if (!nrow(a)) return(NULL)
    ci <- rp_ci(a$n_reject, a$n_tests, a$n_clusters, a$sx2, a$sxn, a$sn2)
    a[, `:=`(ratio = n_reject / n_tests / alpha, lo = ci$lo_rep / alpha, hi = ci$hi_rep / alpha, panel = paste0("alpha = ", fmt_a(alpha)))]
    a[fc, x := i.x, on = "cell_id"]; a[, trait_mode := paste0(TRAIT_NAME[trait], "\n", if (md == "A") "mode A" else "mode B")]
    a
}
dodge <- position_dodge(width = 0.35)
p_power <- function(a, fac, facet) { sc <- scales_for(a); what <- gf$what[gf$factor == fac]
    ggplot(a, aes(x, power, colour = series, shape = series, linetype = series, group = series)) + geom_line(linewidth = 0.7, position = dodge) +
        geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, alpha = 0.6, linetype = "solid", position = dodge, show.legend = FALSE) +
        geom_point(aes(alpha = factor(bad)), size = 2.8, stroke = 1, fill = "white", position = dodge) + scale_alpha_manual(values = c("0" = 1, "1" = 0.35), guide = "none") +
        facet + series_guides(sc, length(sc$breaks)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) + labs(x = paste0(fac, ": ", what), y = "Power") + th }
band <- function() list(annotate("rect", xmin = -Inf, xmax = Inf, ymin = R$type1.conservative_hi_main, ymax = R$type1.inflated_lo_main, fill = "#0aac23", alpha = 0.10), geom_hline(yintercept = 1, colour = "#555555", linewidth = 0.4))
p_type1 <- function(a, fac, facet) { sc <- scales_for(a); what <- gf$what[gf$factor == fac]
    a[, `:=`(yr = pmax(ratio, 0.05), ylo = pmax(lo, 0.05), yhi = pmax(hi, 0.05))]
    ggplot(a, aes(x, yr, colour = series, shape = series, linetype = series, group = series)) + band() + geom_line(linewidth = 0.7, position = dodge) +
        geom_linerange(aes(ymin = ylo, ymax = yhi), linewidth = 0.4, alpha = 0.6, linetype = "solid", position = dodge, show.legend = FALSE) + geom_point(size = 2.8, stroke = 1, fill = "white", position = dodge) +
        facet + series_guides(sc, length(sc$breaks)) + scale_y_log10(breaks = c(0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10, 30, 100), labels = c("<=0.05", "0.1", "0.25", "0.5", "1", "2", "4", "10", "30", "100")) +
        labs(x = paste0(fac, ": ", what), y = "False positives: observed / expected (log scale)") + th }
for (fac in stepped) {
    allp <- list(); allt <- list()
    for (tr in traits) for (md in SS_MODES) {
        if ("power_vs" %in% kinds) { nm <- sprintf("power_vs_%s__%s__%s", fac, tr, md); a <- power_data(fac, tr, md)
            if (is.null(a)) skip_plot(nm, "power_vs", "no power rows for this trait and mode in the cells of this factor", tr, md, fac) else { allp[[nm]] <- a
                save_plot(p_power(a, fac, facet_wrap(~panel)) + labs(title = sprintf("Power against %s: %s, mode %s", fac, TRAIT_NAME[tr], md),
                    subtitle = "Faded point: the method's false-positive rate is above nominal in that cell, so its nominal power is not comparable. Bars: exact 95 % intervals.",
                    caption = "Right panel: each method is held to its own empirical critical value (the alpha-quantile of its null p-values in the same cell)."), nm, "power_vs", tr, md, fac, n_series = data.table::uniqueN(a$series), data = a[, .(series, method_id, test, x, panel, power, lo, hi, n_tests, inflated_here = bad)]) } }
        if ("type1_vs" %in% kinds) { nm <- sprintf("type1_vs_%s__%s__%s", fac, tr, md); a <- type1_data(fac, tr, md)
            if (is.null(a)) skip_plot(nm, "type1_vs", "no resolvable false-positive rate for this trait and mode in the cells of this factor", tr, md, fac) else { allt[[nm]] <- a
                save_plot(p_type1(a, fac, facet_wrap(~panel)) + labs(title = sprintf("False positives against %s: %s, mode %s", fac, TRAIT_NAME[tr], md),
                    subtitle = sprintf("Green band: observed / expected between %g and %g (pass rule 1). Bars: 95 %% intervals that respect replicates.", R$type1.conservative_hi_main, R$type1.inflated_lo_main)),
                    nm, "type1_vs", tr, md, fac, n_series = data.table::uniqueN(a$series), data = a[, .(series, method_id, test, x, alpha, ratio, lo, hi, n_tests, n_reject)]) } }
    }
    if (length(allp)) { a <- data.table::rbindlist(allp); a <- a[grepl("nominal", panel)]
        save_plot(p_power(a, fac, facet_wrap(~trait_mode)) + labs(title = sprintf("Power at %s against %s, every trait and mode", fmt_a(a_pow), fac)), sprintf("power_vs_%s__overview", fac), "power_vs_overview", factor = fac, n_series = data.table::uniqueN(a$series), h = opt$height + 1.5) }
    if (length(allt)) { a <- data.table::rbindlist(allt); a <- a[.rp_aeq(alpha, max(alpha))]
        save_plot(p_type1(a, fac, facet_wrap(~trait_mode)) + labs(title = sprintf("False positives at %s against %s, every trait and mode", fmt_a(max(a$alpha)), fac)), sprintf("type1_vs_%s__overview", fac), "type1_vs_overview", factor = fac, n_series = data.table::uniqueN(a$series), h = opt$height + 1.5) }
}

# ---- QQ plots of the null variants -------------------------------------------------------------------------------------------------
if ("qq" %in% kinds) {
    qc <- if (nzchar(opt$qq_cells)) strsplit(opt$qq_cells, ",", fixed = TRUE)[[1]] else if (!is.null(grid)) grid$cell_id[grid$design %in% c("centre", "special")] else head(sort(unique(cal$cell_id)), 1)
    hs <- if (length(qc)) data.table::fread(file.path(sdir, "hist.tsv.gz"), sep = "\t", header = TRUE, quote = "", colClasses = list(character = c("cell_id", "method_id", "trait", "mode", "analysis", "test")))[set == "null" & cell_id %in% qc] else NULL
    for (cl in qc) for (tr in traits) for (md in SS_MODES) {
        nm <- sprintf("qq__%s__%s__%s", cl, tr, md)
        h <- if (is.null(hs)) NULL else curve_series(hs[cell_id == cl & trait == tr & mode == md], md)
        if (is.null(h) || !nrow(h)) { skip_plot(nm, "qq", "no null p-values for this cell, trait and mode", tr, md, cell = cl); next }
        h <- h[, .(n = sum(n)), by = .(series, who, route, bin)][order(series, -bin)]
        h[, `:=`(cum = cumsum(n), N = sum(n)), by = series]
        h[, `:=`(expected = -log10((cum - n / 2) / N), observed = (bin + 0.5) * RP_BIN_W)]
        N <- max(h$N); e <- 10^(-seq(0, log10(N) + 0.3, length.out = 200)); k <- pmax(1, e * N)
        bd <- data.table::data.table(expected = -log10(e), lo = -log10(stats::qbeta(0.975, k, N - k + 1)), hi = -log10(stats::qbeta(0.025, k, N - k + 1)))
        sc <- scales_for(h); top <- max(h$expected) + 0.2
        p <- ggplot(h, aes(expected, observed, colour = series, linetype = series)) + geom_ribbon(data = bd[expected <= top], aes(expected, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "#bdbdbd", alpha = 0.45) +
            geom_abline(slope = 1, intercept = 0, colour = "#555555", linewidth = 0.4) + geom_line(linewidth = 0.8) +
            scale_colour_manual(values = sc$col, breaks = sc$breaks) + scale_linetype_manual(values = sc$lty, breaks = sc$breaks) + guides(colour = guide_legend(ncol = if (length(sc$breaks) > 4) 2 else 1, byrow = TRUE)) +
            coord_cartesian(xlim = c(0, top), ylim = c(0, max(top * 2, 3))) + labs(x = "Expected -log10 p", y = "Observed -log10 p", title = sprintf("QQ plot of the null variants: cell %s, %s, mode %s", cl, TRAIT_NAME[tr], md),
                subtitle = sprintf("%s null tests per method. Grey: where 95 %% of calibrated methods fall. Above the line = too many small p-values.", format(N, big.mark = ","))) + th
        lam <- h[, .(n_tests = N[1], lambda_median = stats::qchisq(10^(-rp_hist_crit(bin, n, 0.5)), 1, lower.tail = FALSE) / stats::qchisq(0.5, 1, lower.tail = FALSE),
                     lambda_1pct = stats::qchisq(10^(-rp_hist_crit(bin, n, 0.01)), 1, lower.tail = FALSE) / stats::qchisq(0.01, 1, lower.tail = FALSE)), by = series]
        save_plot(p, nm, "qq", tr, md, cell = cl, n_series = length(sc$breaks), w = 8, h = 7, data = lam)
    }
}

# ---- feature ladder: base -> each single feature -> melded -> stacked, without and with the situation ---------------------------------
if ("feature_ladder" %in% kinds) for (tr in traits) for (md in SS_MODES) {
    nm <- sprintf("feature_ladder__%s__%s", tr, md)
    if (is.null(grid)) { skip_plot(nm, "feature_ladder", "the run has no grid.tsv, so cells cannot be sorted into with / without the situation", tr, md); next }
    an <- if (md == "A") "mega" else "la"
    e <- cal[trait == tr & mode == md & analysis == an & !rp_is_sweep(method_id) & grepl("^eng\\.", method_id)]
    if (!nrow(e)) { skip_plot(nm, "feature_ladder", "no engine rows for this trait and mode", tr, md); next }
    e[, feature := rp_feature(method_id)]; e <- e[(md == "A" & test == "total") | (md == "B" & ((feature == "acat" & test == "acat") | (feature != "acat" & test == "joint")))]
    pe <- pw[trait == tr & mode == md & analysis == an & !rp_is_sweep(method_id) & grepl("^eng\\.", method_id) & .rp_aeq(alpha, a_pow)]; pe[, feature := rp_feature(method_id)]
    pe <- pe[(md == "A" & test == "total") | (md == "B" & ((feature == "acat" & test == "acat") | (feature != "acat" & test == "joint")))]
    sel <- function(f, kind) { id <- paste0(if (kind == "clean") "clean." else "with.", if (f %in% controls$feature[controls$kind == "reduction"]) f else "melded"); s <- controls$cells[controls$check_id == id]; if (length(s)) rp_select_cells(grid, s) else character(0) }
    rows <- list()
    for (f in c(intersect(SS_FEATURE_SETS, unique(e$feature)), setdiff(unique(e$feature), SS_FEATURE_SETS))) for (kind in c("clean", "with")) {
        cs <- sel(f, kind); lab <- if (kind == "clean") "Cells WITHOUT the situation the feature is for" else "Cells WITH the situation"
        x <- e[feature == f & cell_id %in% cs]
        if (nrow(x)) { x <- .rp_sum_cal(x, "alpha"); ar <- rp_read_alpha(max(x$n_tests), R$type1.alpha_main, R$min_expected); x <- x[.rp_aeq(alpha, ar)]
            if (nrow(x)) { ci <- rp_ci(x$n_reject, x$n_tests, x$n_clusters, x$sx2, x$sxn, x$sn2)
                rows[[length(rows) + 1L]] <- data.table::data.table(feature = f, cells = lab, panel = "False positives: observed / expected", y = x$n_reject / x$n_tests / x$alpha, lo = ci$lo_rep / x$alpha, hi = ci$hi_rep / x$alpha, alpha = x$alpha) } }
        y <- pe[feature == f & cell_id %in% cs]
        if (nrow(y) && sum(y$n_tests) > 0) { ci <- rp_ci(sum(y$n_reject), sum(y$n_tests))
            rows[[length(rows) + 1L]] <- data.table::data.table(feature = f, cells = lab, panel = paste0("Power at ", fmt_a(a_pow)), y = sum(y$n_reject) / sum(y$n_tests), lo = ci$lo, hi = ci$hi, alpha = a_pow) }
    }
    if (!length(rows)) { skip_plot(nm, "feature_ladder", "no cell of the grid matches the with / without selectors of controls.tsv for the engine versions that ran", tr, md); next }
    d <- clamp(data.table::rbindlist(rows)); d[, feature := factor(feature, levels = c(intersect(SS_FEATURE_SETS, feature), setdiff(unique(feature), SS_FEATURE_SETS)))]
    lv <- c("Cells WITHOUT the situation the feature is for", "Cells WITH the situation")
    # a series with no cell in this grid keeps its legend entry (same colours in every ladder) but says why nothing is drawn
    lv_shown <- ifelse(lv %in% d$cells, lv, paste0(lv, " (no cell in this grid)"))
    d[, cells := factor(lv_shown[match(cells, lv)], levels = lv_shown)]
    bandd <- data.table::data.table(panel = "False positives: observed / expected", ymin = R$type1.conservative_hi_main, ymax = R$type1.inflated_lo_main)
    p <- ggplot(d, aes(feature, y, colour = cells, shape = cells)) + geom_rect(data = bandd, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#0aac23", alpha = 0.10) +
        geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), linewidth = 0.5) + geom_point(position = position_dodge(width = 0.5), size = 3) +
        geom_text(aes(label = lab), position = position_dodge(width = 0.5), hjust = -0.35, size = 3.3, colour = "#191919", show.legend = FALSE) +
        facet_wrap(~panel, scales = "free_y", ncol = 1) + scale_colour_manual(values = c("#257de0", "#f47230"), drop = FALSE) + scale_shape_manual(values = c(16, 17), drop = FALSE) +
        labs(x = "Engine version (one feature added to base at a time; then all in one; then stacked twice)", y = NULL, title = sprintf("Feature ladder: %s, mode %s", TRAIT_NAME[tr], md),
             subtitle = sprintf("False positives are read at the smallest level the pooled cells resolve (%s). Which cells count as with / without: controls.tsv.%s", paste(fmt_a(sort(unique(d$alpha[grepl("False", d$panel)]))), collapse = ", "), clamp_note)) +
        th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
    save_plot(p, nm, "feature_ladder", tr, md, n_series = data.table::uniqueN(d$feature), data = data.table::rbindlist(rows))
}

# ---- correction ladder: each rung a coloured line against the factor that creates a situation (or n) ------------------------------------
# One figure per trait x mode x factor: the factors named in the 'situation' rows of controls.tsv, plus n, that the grid
# steps. x = the factor's steps (centre + its one-at-a-time cells); top: false positives (observed / expected, at one level
# per figure: the smallest the median point resolves; a point that does not resolve it is left out); bottom: power at
# --alpha_power. Headline test: total (mode A, mega), joint (mode B; the Cauchy test for the acat version).
if ("ladder" %in% kinds) {
    sf <- rp_situation_factors(controls); lad_f <- intersect(unique(c(sf$factor, "n")), stepped)
    if (is.null(grid)) skip_plot("ladder__*", "ladder", "the run has no grid.tsv, so there is no factor to draw against")
    else if (!length(lad_f)) skip_plot("ladder__*", "ladder", "no factor named by a situation in controls.tsv (nor n) is stepped in this grid")
    for (fac in lad_f) for (tr in traits) for (md in SS_MODES) {
        nm <- sprintf("ladder__%s__%s__%s", tr, md, fac); an <- if (md == "A") "mega" else "la"; fc <- factor_cells(fac)
        pick_e <- function(x) { x <- x[trait == tr & mode == md & analysis == an & !rp_is_sweep(method_id) & grepl("^eng\\.", method_id) & cell_id %in% fc$cell_id]
            if (!nrow(x)) return(x); x[, feature := rp_feature(method_id)]; x[(md == "A" & test == "total") | (md == "B" & ((feature == "acat" & test == "acat") | (feature != "acat" & test == "joint")))] }
        e <- pick_e(cal); y <- pick_e(pw[.rp_aeq(alpha, a_pow)])
        if (!nrow(e) && !nrow(y)) { skip_plot(nm, "ladder", "no engine rows for this trait and mode in the cells of this factor", tr, md, fac); next }
        rows <- list(); a1 <- NA_real_
        if (nrow(e)) { e[fc, x := i.x, on = "cell_id"]; x <- .rp_sum_cal(e, c("feature", "x", "alpha"))
            a1 <- rp_read_alpha(stats::median(x[, .(n = max(n_tests)), by = .(feature, x)]$n), R$type1.alpha_main, R$min_expected)
            if (!is.na(a1)) { x <- x[.rp_aeq(alpha, a1) & n_tests * alpha >= R$min_expected]
                if (nrow(x)) { ci <- rp_ci(x$n_reject, x$n_tests, x$n_clusters, x$sx2, x$sxn, x$sn2)
                    rows[[1]] <- x[, .(feature, x, panel = paste0("False positives: observed / expected at ", fmt_a(a1)), y = n_reject / n_tests / alpha, lo = ci$lo_rep / alpha, hi = ci$hi_rep / alpha, n_tests, alpha)] } } }
        if (nrow(y)) { y[fc, x := i.x, on = "cell_id"]; y <- y[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = .(feature, x)]; y <- y[n_tests > 0]
            if (nrow(y)) { ci <- rp_ci(y$n_reject, y$n_tests); rows[[2]] <- y[, .(feature, x, panel = paste0("Power at ", fmt_a(a_pow)), y = n_reject / n_tests, lo = ci$lo, hi = ci$hi, n_tests, alpha = a_pow)] } }
        d <- data.table::rbindlist(rows[!vapply(rows, is.null, NA)])
        if (!nrow(d)) { skip_plot(nm, "ladder", "engine rows present but no resolvable false-positive rate and no power rows", tr, md, fac); next }
        rt <- rp_rung_table(unique(d$feature), rungs)
        d <- merge(d, rt[, .(feature = feature_set, label, kind, colour, linetype, shape, order, source)], by = "feature")
        raw <- data.table::copy(d); d <- clamp(d)
        d[, label := factor(label, levels = rt$label)]; d[, panel := factor(panel, levels = unique(panel[order(!grepl("^False", panel))]))]
        bandd <- data.table::data.table(panel = factor(grep("^False", levels(d$panel), value = TRUE), levels = levels(d$panel))); if (nrow(bandd)) bandd[, `:=`(ymin = R$type1.conservative_hi_main, ymax = R$type1.inflated_lo_main)]
        sft <- rp_situation_factors(controls, tr); sit <- sft$features[sft$factor == fac]; what <- gf$what[gf$factor == fac]
        p <- ggplot(d, aes(x, y, colour = label, shape = label, linetype = label, group = label)) + (if (nrow(bandd)) geom_rect(data = bandd, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#0aac23", alpha = 0.10)) +
            geom_line(linewidth = 0.8, position = dodge) + geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, alpha = 0.6, linetype = "solid", position = dodge, show.legend = FALSE) +
            geom_point(size = 2.8, stroke = 1, fill = "white", position = dodge) + geom_text(aes(label = lab), position = dodge, hjust = -0.35, size = 3.3, colour = "#191919", show.legend = FALSE) +
            facet_wrap(~panel, ncol = 1, scales = "free_y") +
            scale_colour_manual(values = setNames(rt$colour, rt$label), breaks = rt$label) + scale_shape_manual(values = setNames(rt$shape, rt$label), breaks = rt$label) +
            scale_linetype_manual(values = setNames(rt$linetype, rt$label), breaks = rt$label) + guides(colour = guide_legend(ncol = if (nrow(rt) > 4) 2 else 1, byrow = TRUE)) +
            labs(x = paste0(fac, ": ", what), y = NULL, title = sprintf("Correction ladder against %s: %s, mode %s", fac, TRAIT_NAME[tr], md),
                 subtitle = paste0(if (length(sit) && nzchar(sit)) paste0("The situation of: ", sit, ". ") else if (fac == "n") "Sample size. " else "",
                                   "One line per rung (solid, colour fixed by rung order); add-ons dashed. Labels: ", if (is.null(rungs)) "method-id words (no rungs.tsv)" else basename(rungs_path), ". Green band: pass rule 1.", clamp_note),
                 caption = paste0("Headline test: ", if (md == "A") "total, pooled (mega) analysis" else "joint test of the local-ancestry analysis (Cauchy for the acat version)", ". Bars: 95 % intervals (false positives: replicate-aware).")) + th
        save_plot(p, nm, "ladder", tr, md, fac, n_series = nrow(rt), h = opt$height + 1.2, data = raw[, .(label, feature, kind, order, colour, linetype, source, x, panel, y, lo, hi, n_tests, alpha)])
    }
}

# ---- rule sweeps: false positives and power against each rule's cutoff ----------------------------------------------------------------
if ("rule_sweep" %in% kinds) for (rl in unique(sweeps$rule)) for (tr in traits) {
    nm <- sprintf("rule_sweep__%s__%s", rl, tr); tags <- sweeps$tag[sweeps$rule == rl]
    s <- cal[trait == tr & rp_is_sweep(method_id) & rp_tag(method_id) %in% tags & !grepl("@", method_id)]
    if (!nrow(s)) { skip_plot(nm, "rule_sweep", "no sweep ids (<method>#<tag>) of this rule in the summaries", tr); next }
    s[, `:=`(tag = rp_tag(method_id), base = sub("#.*$", "", method_id))]; h <- rp_headline(s); s <- s[h, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL]
    x <- .rp_sum_cal(s, c("base", "tag", "alpha")); ar <- rp_read_alpha(min(x$n_tests), R$type1.alpha_main, R$min_expected); x <- x[.rp_aeq(alpha, ar)]
    rows <- list()
    if (nrow(x)) { ci <- rp_ci(x$n_reject, x$n_tests, x$n_clusters, x$sx2, x$sxn, x$sn2); rows[[1]] <- x[, .(base, tag, panel = paste0("False positives: observed / expected at ", fmt_a(ar)), y = n_reject / n_tests / alpha, lo = ci$lo_rep / alpha, hi = ci$hi_rep / alpha)] }
    y <- pw[trait == tr & rp_is_sweep(method_id) & rp_tag(method_id) %in% tags & .rp_aeq(alpha, a_pow)]
    if (nrow(y)) { y[, `:=`(tag = rp_tag(method_id), base = sub("#.*$", "", method_id))]; y <- y[h, on = c("method_id", "trait", "analysis", "test"), nomatch = NULL][, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = .(base, tag)]
        ci <- rp_ci(y$n_reject, y$n_tests); rows[[2]] <- y[, .(base, tag, panel = paste0("Power at ", fmt_a(a_pow)), y = n_reject / n_tests, lo = ci$lo, hi = ci$hi)] }
    d <- data.table::rbindlist(rows[!vapply(rows, is.null, NA)]); if (!nrow(d)) { skip_plot(nm, "rule_sweep", "sweep ids present but nothing resolvable", tr); next }
    raw <- data.table::copy(d); d <- clamp(d)
    d[, tagl := factor(sub("^[a-z_]+=", "", gsub(";[a-z_]+=", " / ", sweeps$args[match(tag, sweeps$tag)])), levels = unique(sub("^[a-z_]+=", "", gsub(";[a-z_]+=", " / ", sweeps$args[sweeps$rule == rl]))))]
    d[, series := paste0(FEAT_NAME[rp_feature(base)], ", ", sub("^eng\\.([a-z]+)\\..*$", "\\1", base))]
    bandd <- data.table::data.table(panel = grep("^False", unique(d$panel), value = TRUE)); if (nrow(bandd)) bandd[, `:=`(ymin = R$type1.conservative_hi_main, ymax = R$type1.inflated_lo_main)]
    p <- ggplot(d, aes(tagl, y, colour = series, shape = series, group = series)) + (if (nrow(bandd)) geom_rect(data = bandd, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#0aac23", alpha = 0.10)) +
        geom_line(position = dodge, linewidth = 0.6) + geom_linerange(aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.4) + geom_point(position = dodge, size = 2.8) + geom_text(aes(label = lab), position = dodge, hjust = -0.35, size = 3.3, colour = "#191919", show.legend = FALSE) + facet_wrap(~panel, scales = "free_y", ncol = 1) +
        scale_colour_manual(values = rep(c("#257de0", "#f47230", "#00b894", "#6a4ce2", "#111111", "#7a7a7a"), length.out = data.table::uniqueN(d$series))) + scale_shape_manual(values = rep(c(16, 17, 15, 18, 4, 8), length.out = data.table::uniqueN(d$series))) +
        labs(x = paste0("Cutoff of ", rl, " (", paste(unique(sub("=.*$", "", unlist(strsplit(sweeps$args[sweeps$rule == rl], ";")))), collapse = " / "), "), all cells pooled"), y = NULL,
             title = sprintf("Rule cutoff sweep: %s, %s", rl, TRAIT_NAME[tr]), subtitle = paste0("A flat line means the cutoff does not matter here. Green band: pass rule 1.", clamp_note)) + th + guides(colour = guide_legend(ncol = 2))
    save_plot(p, nm, "rule_sweep", tr, n_series = data.table::uniqueN(d$series), data = raw[, cutoff := sweeps$args[match(tag, sweeps$tag)]])
}

# ---- meta layer: fixed effect, RE2, MR-MEGA, mega, mega + heterogeneity joint, RE2 on mega ----------------------------------------------
if ("meta_layer" %in% kinds) for (tr in traits) {
    nm <- sprintf("meta_layer__%s", tr)
    ML <- c(fe = "Strata, fixed-effect meta", re2 = "Strata, Han-Eskin RE2", mrmega = "Strata, MR-MEGA", total = "Mega (one pooled model)", mega_joint = "Mega + heterogeneity (joint test)", mega_re2 = "RE2 on top of mega")
    MLC <- c("#257de0", "#f47230", "#00b894", "#111111", "#008a17", "#6a4ce2"); MLS <- c(16, 17, 15, 4, 18, 8)
    ups <- unique(sub("^[^@]*@", "", cal$method_id[cal$trait == tr & cal$analysis == "meta" & !rp_is_sweep(cal$method_id)]))
    up <- if ("eng.strat.melded" %in% ups) "eng.strat.melded" else if ("eng.strat.base" %in% ups) "eng.strat.base" else if (length(ups)) sort(ups)[1] else NA
    if (is.na(up)) { skip_plot(nm, "meta_layer", "no meta-layer rows (meta.*@<upstream>) for this trait", tr); next }
    megaid <- sub("\\.strat", ".mega", up)
    pick <- function(d) d[(analysis == "meta" & method_id %in% paste0(c("meta.fe@", "meta.re2@", "meta.mrmega@", "meta.megare2@"), up) & test %in% c("fe", "re2", "mrmega", "mega_re2")) | (method_id == megaid & test == "total") | (method_id == "mega.hetjoint" & test == "mega_joint")]
    cells <- if (is.null(grid)) data.table::data.table(cell_id = unique(cal$cell_id), x = factor("all cells")) else { g <- grid[design == "centre" | (design == "oat" & stepped == "effect_pattern")]; g[, .(cell_id, x = x_of("effect_pattern", effect_pattern))] }
    y <- pick(pw[trait == tr & .rp_aeq(alpha, a_pow) & cell_id %in% cells$cell_id]); x <- pick(cal[trait == tr & cell_id %in% cells$cell_id])
    rows <- list()
    if (nrow(y)) { y[cells, xx := i.x, on = "cell_id"]; y <- y[, .(n_tests = sum(n_tests), n_reject = sum(n_reject)), by = .(test, xx)]; ci <- rp_ci(y$n_reject, y$n_tests)
        rows[[1]] <- y[, .(test, xx, panel = paste0("Power at ", fmt_a(a_pow)), y = n_reject / n_tests, lo = ci$lo, hi = ci$hi)] }
    if (nrow(x)) { x[cells, xx := i.x, on = "cell_id"]; x <- .rp_sum_cal(x, c("test", "xx", "alpha")); ar <- rp_read_alpha(min(x$n_tests), R$type1.alpha_main, R$min_expected); x <- x[.rp_aeq(alpha, ar)]
        if (nrow(x)) { ci <- rp_ci(x$n_reject, x$n_tests, x$n_clusters, x$sx2, x$sxn, x$sn2); rows[[2]] <- x[, .(test, xx, panel = paste0("False positives: observed / expected at ", fmt_a(ar)), y = n_reject / n_tests / alpha, lo = ci$lo_rep / alpha, hi = ci$hi_rep / alpha)] } }
    d <- data.table::rbindlist(rows[!vapply(rows, is.null, NA)]); if (!nrow(d)) { skip_plot(nm, "meta_layer", "meta-layer rows present but nothing to draw", tr); next }
    raw <- data.table::copy(d)[, series := ML[test]]; d <- clamp(d); d[, series := factor(ML[test], levels = ML)]; d[, panel := factor(panel, levels = unique(panel))]
    bandd <- data.table::data.table(panel = factor(grep("^False", levels(d$panel), value = TRUE), levels = levels(d$panel))); if (nrow(bandd)) bandd[, `:=`(ymin = R$type1.conservative_hi_main, ymax = R$type1.inflated_lo_main)]
    p <- ggplot(d, aes(xx, y, colour = series, shape = series, group = series)) + (if (nrow(bandd)) geom_rect(data = bandd, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#0aac23", alpha = 0.10)) +
        geom_line(position = dodge, linewidth = 0.7) + geom_linerange(aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.4) + geom_point(position = dodge, size = 3, stroke = 1) + geom_text(aes(label = lab), position = dodge, hjust = -0.35, size = 3.3, colour = "#191919", show.legend = FALSE) + facet_wrap(~panel, scales = "free_y") +
        scale_colour_manual(values = setNames(MLC, ML), drop = TRUE) + scale_shape_manual(values = setNames(MLS, ML), drop = TRUE) + guides(colour = guide_legend(ncol = 2)) +
        labs(x = "Effect pattern across ancestry backgrounds (shared = no heterogeneity)", y = NULL, title = sprintf("Meta-analysis layer: %s", TRAIT_NAME[tr]),
             subtitle = sprintf("Strata analysed by %s; the mega line is %s. Power on the left is only comparable for methods inside the band on the right.%s", up, megaid, clamp_note)) + th
    save_plot(p, nm, "meta_layer", tr, "A", n_series = data.table::uniqueN(d$series), data = raw[, .(series, test, x = xx, panel, y, lo, hi)])
}

# ---- runtime ----------------------------------------------------------------------------------------------------------------------------
if ("runtime" %in% kinds) { rt <- data.table::fread(file.path(sdir, "runtime.tsv"), sep = "\t", quote = "", colClasses = list(character = c("cell_id", "method_id", "trait", "mode", "analysis")))
    for (tr in traits) { nm <- sprintf("runtime__%s", tr)
        d <- rt[trait == tr & !rp_is_sweep(method_id) & n_ok > 0 & !is.na(sec_per_1k_tests), .(sec = stats::median(sec_per_1k_tests), lo = min(sec_per_1k_tests), hi = max(sec_per_1k_tests), n_cells = .N), by = .(method_id, mode)]
        if (!nrow(d)) { skip_plot(nm, "runtime", "no completed call with a runtime for this trait", tr); next }
        d[, fam := ifelse(grepl("^eng\\.|^ref\\.", method_id), "Engine", ifelse(grepl("^cmp\\.", method_id), "Comparator", "Meta layer"))]; d[, method_id := factor(method_id, levels = d[order(sec), unique(method_id)])]
        p <- ggplot(d, aes(sec, method_id, colour = fam, shape = fam)) + geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.6) + geom_point(size = 3) + scale_x_log10() +
            scale_colour_manual(values = c(Engine = "#111111", Comparator = "#257de0", "Meta layer" = "#f47230")) + scale_shape_manual(values = c(Engine = 15, Comparator = 17, "Meta layer" = 16)) +
            labs(x = "Seconds per 1,000 tests (log scale): median over cells, bar = fastest to slowest cell", y = NULL, title = sprintf("Runtime: %s", TRAIT_NAME[tr]), subtitle = "Wall time of the method call divided by the test rows it returned; one core unless the method group is cmp_ext.") + th
        save_plot(p, nm, "runtime", tr, n_series = nrow(d), h = max(4, 1.5 + 0.28 * nrow(d)), data = d) } }

# ---- scoreboard: method x block ----------------------------------------------------------------------------------------------------------
if ("scoreboard" %in% kinds) { sb <- data.table::fread(file.path(sdir, "scoreboard.tsv"), sep = "\t", quote = "", colClasses = list(character = c("method_id", "trait", "mode", "analysis", "test", "block", "state")))
    sb_traits <- if (nzchar(opt$traits)) traits else intersect(names(SS_TRAITS), sb$trait)       # also traits whose every call failed or was not installed
    d <- sb[state != "not_run" & trait %in% sb_traits]
    if (!nrow(d)) skip_plot("scoreboard", "scoreboard", "no method was called") else {
        ST <- c(pass = "pass", fail_inflated = "FAIL: inflated", fail_conservative = "FAIL: conservative", too_few_nulls = "outside nominal, too few nulls to call a FAIL", not_resolvable = "too few tests to judge", failed = "run failed", not_applicable = "not applicable", not_installed = "not installed")
        SC <- c("#0aac23", "#dc3c3d", "#f18a59", "#f2d99c", "#d9d9d9", "#6a4ce2", "#f4f4f4", "#9a9a9a"); SY <- c("ok", "F+", "F-", "?n", "?", "X", "n/a", "--")
        d[, `:=`(st = factor(ST[state], levels = ST), sym = SY[match(state, names(ST))], trait = factor(TRAIT_NAME[trait], levels = TRAIT_NAME))]
        # methods never run in any cell or trait (only "not installed" / "not applicable") get no row: they are named
        # in the caption instead, so the rows that carry a verdict stay readable
        idle <- d[, .(idle = all(state %in% c("not_installed", "not_applicable"))), by = method_id][idle == TRUE, method_id]
        if (length(idle) == data.table::uniqueN(d$method_id)) idle <- character(0)     # nothing ran anywhere: keep every row, the tiles say why
        d <- d[!method_id %in% idle]
        d[, method_id := factor(method_id, levels = rev(sort(unique(method_id))))]
        # special and interaction blocks are named by the factors they move, which can be ten names long: the column
        # gets a short label and the caption spells it out
        long <- sort(unique(d$block[grepl("^(special|interaction): ", d$block)]))
        short <- if (length(long)) paste0(sub(":.*$", "", long), " ", ave(seq_along(long), sub(":.*$", "", long), FUN = seq_along)) else character(0)
        key <- if (length(long)) paste0(short, " = ", sub("^[a-z]+: ", "", gsub("+", ", ", long, fixed = TRUE)), collapse = "; ") else ""
        d[block %in% long, block := short[match(block, long)]]
        nb <- data.table::uniqueN(d$block); nt <- data.table::uniqueN(d$trait); nc <- if (nb * nt > 40) 1L else if (nb * nt > 16) 2L else nt
        p <- ggplot(d, aes(block, method_id, fill = st)) + geom_tile(colour = "white", linewidth = 0.8) + geom_text(aes(label = sym), size = 2.6, colour = "#191919") + facet_wrap(~trait, ncol = nc) +
            scale_fill_manual(values = setNames(SC, ST), drop = FALSE) + labs(x = "Block: the factor stepped (or the centre / special cells)", y = NULL, title = "Scoreboard: false-positive control by method and block",
                subtitle = sprintf("Pass rule 1 on each method's headline test, pooled over the block's cells, read at %s where the tests allow it (else the smallest level they resolve). FAIL only when the interval excludes nominal AND null tests x alpha >= %g; else 'too few nulls'. Planted-fault cells are included: naive methods are meant to fail there.", fmt_a(R$type1.alpha_main), R$type1.fail_min_expected),
            caption = paste0(if (nzchar(key)) paste0("Blocks: ", key, ". ") else "", if (length(idle)) paste0("Not run in any cell (not installed or not applicable), so no row, with or without a meta layer on top: ", paste(sort(unique(sub("^[^@]*@", "", idle))), collapse = ", "), ".") else "")) +
            th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 9, lineheight = 0.85), panel.grid = element_blank()) + guides(fill = guide_legend(nrow = 2))
        save_plot(p, "scoreboard", "scoreboard", n_series = data.table::uniqueN(d$method_id), w = min(40, max(opt$width, 3.5 + 0.55 * nb * nc)), h = min(48, max(5, 3 + (0.5 + 0.24 * data.table::uniqueN(d$method_id)) * ceiling(nt / nc)))) } }

man <- if (length(manifest)) data.table::rbindlist(manifest) else data.table::data.table(file = character(0), kind = character(0), trait = character(0), mode = character(0), factor = character(0), cell_id = character(0), drawn = integer(0), n_series = integer(0), note = character(0))
mf <- file.path(pdir, "plots.tsv")                                  # a partial run (--kinds, --traits) keeps the rows of the figures it did not touch
if (file.exists(mf) && (nzchar(opt$kinds) || nzchar(opt$traits))) { old <- tryCatch(data.table::fread(mf, sep = "\t", quote = "", colClasses = list(character = c("file", "kind", "trait", "mode", "factor", "cell_id", "note"))), error = function(e) NULL)
    if (!is.null(old)) man <- rbind(old[!file %in% man$file], man) }
ss_fwrite(man, mf)
ss_log("plots: ", sum(man$drawn), " figure(s) drawn (PNG + PDF), ", sum(man$drawn == 0L), " not drawn; list in ", file.path(pdir, "plots.tsv"))
