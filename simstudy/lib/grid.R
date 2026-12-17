# simstudy/lib/grid.R: the cell grid (INTERFACES.md section 2). The generator (simstudy/chain/) builds grid.tsv from
# grid_factors.tsv; this file only says what a valid grid is.
SS_GRID_LEAD <- c("cell_id", "design", "stepped")          # then every factor of grid_factors.tsv, in its order
SS_GRID_DESIGNS <- c("centre", "oat", "interaction", "special")

ss_grid_factors <- function(path = file.path(SS_ROOT, "lib", "grid_factors.tsv")) {
    f <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", colClasses = "character", na.strings = NULL)
    if (!identical(names(f), c("factor", "type", "centre", "steps", "what"))) ss_stop(path, ": columns must be factor type centre steps what")
    if (anyDuplicated(f$factor) || !all(f$type %in% c("int", "num", "chr"))) ss_stop(path, ": duplicated factor or bad type")
    f[]
}
ss_factor_steps <- function(f, name) { s <- f$steps[f$factor == name]; if (!length(s) || !nzchar(s)) character(0) else strsplit(s, "|", fixed = TRUE)[[1]] }
ss_grid_cols <- function(f = ss_grid_factors()) c(SS_GRID_LEAD, f$factor)
ss_cell_id <- function(i) sprintf("c%05d", as.integer(i))

ss_read_grid <- function(path) {
    g <- data.table::fread(path, sep = "\t", header = TRUE, quote = "", na.strings = "NA", colClasses = "character")
    f <- ss_grid_factors()
    for (i in seq_len(nrow(f))) if (f$factor[i] %in% names(g)) {
        conv <- switch(f$type[i], int = as.integer, num = as.numeric, chr = as.character)
        v <- suppressWarnings(conv(g[[f$factor[i]]])); if (anyNA(v)) ss_stop(path, ": column ", f$factor[i], " must be ", f$type[i], " without NA")
        data.table::set(g, j = f$factor[i], value = v)
    }
    prob <- ss_validate_grid(g, f); if (length(prob)) ss_stop(path, " is not a valid grid:\n  ", paste(prob, collapse = "\n  "))
    g[]
}
ss_validate_grid <- function(g, f = ss_grid_factors()) {
    prob <- character(0); add <- function(...) prob <<- c(prob, paste0(...))
    want <- ss_grid_cols(f)
    if (!identical(names(g), want)) return(paste0("columns must be exactly, in this order: ", paste(want, collapse = " ")))
    if (!nrow(g)) return("no cells")
    if (!identical(g$cell_id, ss_cell_id(seq_len(nrow(g))))) add("cell_id must be c00001, c00002, ... in row order (a cell's row number seeds it)")
    if (!all(g$design %in% SS_GRID_DESIGNS)) add("design must be one of ", paste(SS_GRID_DESIGNS, collapse = ", "))
    st <- unique(unlist(strsplit(g$stepped[g$stepped != "none"], "+", fixed = TRUE)))
    if (!all(st %in% f$factor)) add("stepped names a factor that is not in grid_factors.tsv: ", paste(setdiff(st, f$factor), collapse = ", "))
    if (any((g$design == "centre") != (g$stepped == "none"))) add("design centre <-> stepped none")
    if (any(g$design == "oat" & grepl("+", g$stepped, fixed = TRUE))) add("an oat cell steps exactly one factor")
    num <- function(x) as.numeric(g[[x]])
    if (any(!num("k_anc") %in% SS_K_RANGE)) add("k_anc must be 2..7")
    for (p in c("frac_admixed", "minority_share", "fam_share", "fam_minority_enrich", "prevalence", "event_rate", "competing_rate", "mrd_zero_share", "h2_bg"))
        if (any(num(p) < 0 | num(p) > 1)) add(p, " must be in [0, 1]")
    for (p in c("fst", "af_gap_local", "dosage_noise", "la_error")) if (any(num(p) < 0 | num(p) >= 1)) add(p, " must be in [0, 1)")
    if (any(num("maf") <= 0 | num("maf") > 0.5)) add("maf must be in (0, 0.5]")
    for (p in c("n", "m_null", "reps_per_block", "n_blocks")) if (any(num(p) < 1)) add(p, " must be >= 1")
    for (p in c("m_bg", "n_causal", "seed")) if (any(num(p) < 0)) add(p, " must be >= 0")
    if (any(num("minority_share") * num("k_anc") > 1 + 1e-9)) add("minority_share cannot exceed 1 / k_anc (it is the SMALLEST background's share)")
    enum <- list(fam_structure = c("sibpair", "parent_child", "trio", "nuclear4", "threegen", "mixed"), maf_pattern = c("similar", "differ"),
                 effect_pattern = c("shared", "graded", "focal", "opposite"), censoring = c("uniform", "admin", "anc_dependent"),
                 nonph = c("none", "early", "late", "delayed_converging", "smooth"), quant_shape = c("normal", "skew", "heavy"),
                 frailty_misfit = c("none", "gamma", "positive_stable", "two_point", "heavy"),
                 visit_detection = c("off", "3mo", "6mo", "3mo_jitter"))
    for (p in names(enum)) if (!all(g[[p]] %in% enum[[p]])) add(p, " must be one of ", paste(enum[[p]], collapse = ", "))
    if (any(g$frailty_misfit != "none" & num("h2_bg") <= 0)) add("frailty_misfit other than none needs h2_bg > 0 (the frailty is the polygenic part)")
    am <- g$admix_mean[g$admix_mean != "auto"]
    if (length(am)) { okm <- mapply(function(s, k) { v <- suppressWarnings(as.numeric(strsplit(s, ",")[[1]])); length(v) == k && !anyNA(v) && abs(sum(v) - 1) < 1e-6 && all(v > 0) },
                                    am, num("k_anc")[g$admix_mean != "auto"]); if (!all(okm)) add("admix_mean must be 'auto' or k_anc positive proportions that sum to 1") }
    prob
}
# ss_admix_mean(cell): the K mean global-ancestry proportions of a cell. "auto": background K (the minority) gets
# minority_share, the others share the rest equally.
ss_admix_mean <- function(admix_mean, k_anc, minority_share) {
    if (admix_mean != "auto") return(as.numeric(strsplit(admix_mean, ",")[[1]]))
    c(rep((1 - minority_share) / (k_anc - 1), k_anc - 1), minority_share)
}
