#!/usr/bin/env Rscript
# ============================================================================
# compare_2x2.R: the 2x2 comparison, harmonization {naive, ours} x engine {common, ours} (10 Dec 2026)
# ============================================================================
# docs/COMMON_PRACTICE_2X2.md. Four result sets, each a directory laid out as both engines write it:
#     <DIR>/<trait>/<stratum>.sumstats.gz                  one stratum (AFR, AMR, EUR, ... or POOLED)
#     <DIR>/<trait>/POOLED.ivw_descriptive.sumstats.gz     the fixed-effect meta-analysis across strata ("META" here)
# (results/gwas/ of our engine; gwas_common_practice/ of bin/common_practice_gwas.sh and its submit script.)
#
#   Rscript compare_2x2.R \
#       --sets naive:common=DIR1,naive:ours=DIR2,ours:common=DIR3,ours:ours=DIR4 \
#       [--traits mrd,efs] [--strata AFR,AMR,EUR,META] [--p_col P_TOTAL] [--beta_col BETA_TOTAL] \
#       [--window 500000] [--testable_col TESTABLE_TOTAL] --out_prefix OUT/compare_2x2
#
# Writes
#   OUT.per_set.tsv   per trait x stratum x set: variants, lambda, loci at 5e-8 and at 1e-6, the top variant
#   OUT.loci.tsv      every lead variant (distance clumping: the smallest P, then nothing else within --window)
#   OUT.pairs.tsv     per trait x stratum x pair of sets (6 pairs): what differs (harmonization / engine / both),
#                     shared variants, allele flips, lead-locus overlap and Jaccard, effect-size slope (OLS of
#                     B on A) and correlation at all shared variants and at those with P < 1e-6 in either,
#                     sign agreement, lambda of each. The OLS slope is pulled toward 0 by the sampling noise of A's
#                     estimates (regression dilution), so a slope below 1 is attenuation, not "B's effects are smaller".
#   OUT.md            the same in plain language
#   OUT.<trait>.<stratum>.png  Manhattan plots (top row) and QQ plots (bottom row) of the sets side by side
#
# Variants are matched on CHR:POS ("chr" stripped) and their REF/ALT: same alleles keep the sign, swapped alleles
# flip it, anything else is left out and counted. The compared test is --p_col / --beta_col (default the
# total-dose test, P_TOTAL / BETA_TOTAL: the one test both engines run; the common-practice tables have no P_JOINT).
# Refuses, naming it, a set directory that does not exist, a trait or stratum named on the command line that a set
# does not have, and a table without the compared columns.
# Rows: a variant its engine marked untestable (--testable_col = 0, when the table has the column) is left out of
# lambda, loci and pairs, as our engine's own summaries do; a P of 0 (underflow at a top hit) is kept, set to the
# smallest double, and counted (per_set n_p_zero).
# ============================================================================
suppressPackageStartupMessages({
    library(data.table)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--sets", type = "character", help = "harm:engine=DIR, comma-separated (normally four)"),
    make_option("--traits", type = "character", default = "", help = "traits (default: those every set has)"),
    make_option("--strata", type = "character", default = "", help = "strata, META for the pooled table (default: those any set has)"),
    make_option("--p_col", type = "character", default = "P_TOTAL"),
    make_option("--beta_col", type = "character", default = "BETA_TOTAL"),
    make_option("--window", type = "integer", default = 500000L, help = "clumping / locus-matching distance, bp"),
    make_option("--suggestive", type = "double", default = 1e-6),
    make_option("--genome_wide", type = "double", default = 5e-8),
    make_option("--testable_col", type = "character", default = "TESTABLE_TOTAL", help = "rows with 0 here are left out; 'none' keeps all"),
    make_option("--no_plots", action = "store_true", default = FALSE),
    make_option("--out_prefix", type = "character")
)))

refuse <- function(...) { message("ERROR: compare_2x2: ", ...); quit(status = 1) }
if (is.null(opt$sets) || !nzchar(opt$sets)) refuse("--sets is required (harm:engine=DIR, comma-separated)")
if (is.null(opt$out_prefix) || !nzchar(opt$out_prefix)) refuse("--out_prefix is required")
dir.create(dirname(opt$out_prefix), showWarnings = FALSE, recursive = TRUE)

# ---- the sets -----------------------------------------------------------------------------------------------
parts <- trimws(strsplit(opt$sets, ",", fixed = TRUE)[[1]])
parts <- parts[nzchar(parts)]
if (!all(grepl("^[^:=]+:[^:=]+=.+$", parts)))
    refuse("each --sets entry is harm:engine=DIR; not: ", paste(parts[!grepl("^[^:=]+:[^:=]+=.+$", parts)], collapse = ", "))
sets <- data.table(label = sub("=.*$", "", parts), dir = sub("^[^=]+=", "", parts))
sets[, harm := sub(":.*$", "", label)]
sets[, engine := sub("^.*:", "", label)]
if (anyDuplicated(sets$label)) refuse("a set is named twice: ", paste(sets$label[duplicated(sets$label)], collapse = ", "))
if (nrow(sets) < 2) refuse("at least two sets are needed (four for the 2x2)")
for (i in seq_len(nrow(sets)))
    if (!dir.exists(sets$dir[i])) refuse("set ", sets$label[i], ": directory ", sets$dir[i], " does not exist")

file_of <- function(dir, trait, stratum)
    file.path(dir, trait, if (stratum == "META") "POOLED.ivw_descriptive.sumstats.gz" else paste0(stratum, ".sumstats.gz"))
strata_in <- function(dir, trait) {
    f <- list.files(file.path(dir, trait), pattern = "\\.sumstats\\.gz$")
    s <- sub("\\.sumstats\\.gz$", "", f)
    s[s == "POOLED.ivw_descriptive"] <- "META"
    s
}

split_arg <- function(x) { v <- trimws(strsplit(x, ",", fixed = TRUE)[[1]]); v[nzchar(v)] }
traits <- split_arg(opt$traits)
if (length(traits) == 0) {
    per <- lapply(sets$dir, function(d) basename(list.dirs(d, recursive = FALSE)))
    traits <- sort(Reduce(intersect, per))
    if (length(traits) == 0) refuse("no trait directory is common to every set (", paste(sets$dir, collapse = ", "), ")")
} else {
    for (i in seq_len(nrow(sets))) for (t in traits)
        if (!dir.exists(file.path(sets$dir[i], t))) refuse("set ", sets$label[i], " has no trait ", t, " (", file.path(sets$dir[i], t), ")")
}
strata_req <- split_arg(opt$strata)

# ---- reading ------------------------------------------------------------------------------------------------
read_set <- function(path, label) {
    x <- fread(path, showProgress = FALSE)
    need <- c("CHR", "POS", "REF", "ALT", opt$p_col, opt$beta_col)
    miss <- setdiff(need, names(x))
    if (length(miss)) refuse("set ", label, ": ", path, " has no column ", paste(miss, collapse = ", "))
    if (opt$testable_col != "none" && opt$testable_col %in% names(x)) x <- x[is.na(get(opt$testable_col)) | get(opt$testable_col) != 0]
    x <- x[, .(CHR = chr_num(CHR),
               POS = as.integer(POS), REF = toupper(REF), ALT = toupper(ALT),
               P = as.numeric(get(opt$p_col)), BETA = as.numeric(get(opt$beta_col)))]
    x <- x[!is.na(CHR) & !is.na(POS) & !is.na(P) & P >= 0 & P <= 1]
    n0 <- sum(x$P == 0)
    if (n0) { message("compare_2x2: set ", label, ": ", path, ": ", n0, " row(s) with P = 0 kept at P = ", .Machine$double.xmin); x[P == 0, P := .Machine$double.xmin] }
    last_n_p_zero <<- n0
    x[, KEY := paste(CHR, POS, sep = ":")]
    # one row per position (a multi-allelic site keeps its smallest P)
    setorder(x, P)
    x[!duplicated(KEY)]
}

chr_num <- function(v) {
    v <- toupper(sub("^chr", "", as.character(v), ignore.case = TRUE))
    v[v == "X"] <- "23"; v[v == "Y"] <- "24"
    suppressWarnings(as.integer(v))
}

lambda_of <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)

clump <- function(x, thr) {
    h <- x[P < thr][order(P)]
    if (nrow(h) == 0) return(h[0])
    keep <- logical(nrow(h))
    for (i in seq_len(nrow(h))) {
        prev <- h[keep]
        if (!any(prev$CHR == h$CHR[i] & abs(prev$POS - h$POS[i]) <= opt$window)) keep[i] <- TRUE
    }
    h[keep]
}

# leads of A that have a lead of B on the same chromosome within the window
matched <- function(a, b) {
    if (nrow(a) == 0 || nrow(b) == 0) return(rep(FALSE, nrow(a)))
    vapply(seq_len(nrow(a)), function(i) any(b$CHR == a$CHR[i] & abs(b$POS - a$POS[i]) <= opt$window), logical(1))
}

fmt <- function(v, d = 3) ifelse(is.na(v), "NA", trimws(formatC(v, digits = d, format = "g")))

# ---- the comparison -----------------------------------------------------------------------------------------
per_set <- list(); loci <- list(); pairs <- list(); plots <- character()
for (t in traits) {
    strata <- strata_req
    if (length(strata) == 0) {
        strata <- unique(unlist(lapply(sets$dir, strata_in, trait = t)))
        strata <- c(sort(setdiff(strata, "META")), intersect("META", strata))
    } else {
        for (i in seq_len(nrow(sets))) for (s in strata) {
            f <- file_of(sets$dir[i], t, s)
            if (!file.exists(f)) refuse("set ", sets$label[i], ", trait ", t, ": stratum ", s, " has no table (", f, ")")
        }
    }
    for (s in strata) {
        dat <- list()
        for (i in seq_len(nrow(sets))) {
            f <- file_of(sets$dir[i], t, s)
            lab <- sets$label[i]
            if (!file.exists(f)) {
                per_set[[length(per_set) + 1]] <- data.table(trait = t, stratum = s, set = lab, harmonization = sets$harm[i],
                    engine = sets$engine[i], status = "no table", n_variants = NA_integer_, n_p_zero = NA_integer_, lambda = NA_real_,
                    n_loci_gw = NA_integer_, n_loci_suggestive = NA_integer_, top_variant = NA_character_, top_p = NA_real_, file = f)
                next
            }
            x <- read_set(f, lab)
            dat[[lab]] <- x
            lgw <- clump(x, opt$genome_wide); lsg <- clump(x, opt$suggestive)
            per_set[[length(per_set) + 1]] <- data.table(trait = t, stratum = s, set = lab, harmonization = sets$harm[i],
                engine = sets$engine[i], status = "ok", n_variants = nrow(x), n_p_zero = last_n_p_zero, lambda = if (nrow(x)) lambda_of(x$P) else NA_real_,
                n_loci_gw = nrow(lgw), n_loci_suggestive = nrow(lsg),
                top_variant = if (nrow(x)) x$KEY[1] else NA_character_, top_p = if (nrow(x)) x$P[1] else NA_real_, file = f)
            if (nrow(lsg))
                loci[[length(loci) + 1]] <- data.table(trait = t, stratum = s, set = lab, CHR = lsg$CHR, POS = lsg$POS,
                    REF = lsg$REF, ALT = lsg$ALT, P = lsg$P, BETA = lsg$BETA, genome_wide = lsg$P < opt$genome_wide)
        }
        labs <- names(dat)
        if (length(labs) >= 2) for (ia in 1:(length(labs) - 1)) for (ib in (ia + 1):length(labs)) {
            A <- labs[ia]; B <- labs[ib]
            ha <- sets$harm[sets$label == A]; hb <- sets$harm[sets$label == B]
            ea <- sets$engine[sets$label == A]; eb <- sets$engine[sets$label == B]
            differs <- if (ha != hb && ea != eb) "both" else if (ha != hb) "harmonization" else if (ea != eb) "engine" else "neither"
            m <- merge(dat[[A]], dat[[B]], by = "KEY", suffixes = c(".a", ".b"))
            same <- m$REF.a == m$REF.b & m$ALT.a == m$ALT.b
            swap <- m$REF.a == m$ALT.b & m$ALT.a == m$REF.b
            n_mismatch <- sum(!(same | swap))
            m <- m[same | swap]
            m[, BETA.b := ifelse(REF.a == REF.b & ALT.a == ALT.b, BETA.b, -BETA.b)]
            n_flipped <- sum(swap)
            fit <- function(mm) {
                mm <- mm[is.finite(BETA.a) & is.finite(BETA.b)]
                if (nrow(mm) < 3 || sd(mm$BETA.a) == 0 || sd(mm$BETA.b) == 0) return(c(n = nrow(mm), slope = NA, r = NA, sign = NA))
                c(n = nrow(mm), slope = unname(coef(lm(BETA.b ~ BETA.a, data = mm))[2]), r = cor(mm$BETA.a, mm$BETA.b),
                  sign = mean(sign(mm$BETA.a) == sign(mm$BETA.b)))
            }
            fa <- fit(m)
            fs <- fit(m[P.a < opt$suggestive | P.b < opt$suggestive])
            res <- list()
            for (thr in c(opt$genome_wide, opt$suggestive)) {
                la <- clump(dat[[A]], thr); lb <- clump(dat[[B]], thr)
                ma <- matched(la, lb); mb <- matched(lb, la)
                ov <- sum(ma)
                res[[length(res) + 1]] <- c(nA = nrow(la), nB = nrow(lb), ov = ov,
                    jac = if (nrow(la) + nrow(lb) - ov > 0) ov / (nrow(la) + nrow(lb) - ov) else NA,
                    onlyA = sum(!ma), onlyB = sum(!mb))
            }
            pairs[[length(pairs) + 1]] <- data.table(trait = t, stratum = s, set_a = A, set_b = B, what_differs = differs,
                n_shared = nrow(m), n_flipped = n_flipped, n_allele_mismatch = n_mismatch,
                lambda_a = lambda_of(dat[[A]]$P), lambda_b = lambda_of(dat[[B]]$P),
                loci_gw_a = res[[1]][["nA"]], loci_gw_b = res[[1]][["nB"]], loci_gw_shared = res[[1]][["ov"]],
                loci_gw_jaccard = res[[1]][["jac"]], loci_gw_only_a = res[[1]][["onlyA"]], loci_gw_only_b = res[[1]][["onlyB"]],
                loci_sugg_a = res[[2]][["nA"]], loci_sugg_b = res[[2]][["nB"]], loci_sugg_shared = res[[2]][["ov"]],
                loci_sugg_jaccard = res[[2]][["jac"]], loci_sugg_only_a = res[[2]][["onlyA"]], loci_sugg_only_b = res[[2]][["onlyB"]],
                beta_slope_all = fa[["slope"]], beta_r_all = fa[["r"]], beta_sign_agree_all = fa[["sign"]],
                n_suggestive_either = fs[["n"]], beta_slope_suggestive = fs[["slope"]], beta_r_suggestive = fs[["r"]],
                beta_sign_agree_suggestive = fs[["sign"]])
        }
        # ---- plots: Manhattan on top, QQ below, one column per set ----------------------------------------------
        if (!opt$no_plots && length(dat)) {
            png_f <- paste0(opt$out_prefix, ".", t, ".", s, ".png")
            png(png_f, width = 420 * nrow(sets), height = 760, res = 96)
            op <- par(mfrow = c(2, nrow(sets)), mar = c(4, 4, 3, 1))
            for (lab in sets$label) {
                x <- dat[[lab]]
                if (is.null(x) || nrow(x) == 0) { plot.new(); title(paste0(lab, "\n(no table)")); next }
                o <- x[order(CHR, POS)]
                off <- o[, .(len = max(POS)), by = CHR][order(CHR)]
                off[, start := c(0, head(cumsum(as.numeric(len)), -1))]
                o <- merge(o, off[, .(CHR, start)], by = "CHR")
                ymax <- max(-log10(c(opt$genome_wide, o$P)), na.rm = TRUE) * 1.05
                plot(o$POS + o$start, -log10(o$P), pch = 20, cex = 0.4, col = c("#156082", "#7f7f7f")[(o$CHR %% 2) + 1],
                     xaxt = "n", xlab = "chromosome", ylab = expression(-log[10](P)), ylim = c(0, ymax),
                     main = paste0(lab, "  (", t, ", ", s, ")"))
                mids <- off$start + off$len / 2
                axis(1, at = mids, labels = off$CHR, cex.axis = 0.6)
                abline(h = -log10(c(opt$genome_wide, opt$suggestive)), lty = c(1, 2), col = c("#C00000", "#E97132"))
            }
            for (lab in sets$label) {
                x <- dat[[lab]]
                if (is.null(x) || nrow(x) == 0) { plot.new(); next }
                obs <- sort(-log10(x$P), decreasing = TRUE)
                ex <- -log10(ppoints(length(obs)))
                lim <- max(c(obs, ex)) * 1.05
                plot(ex, obs, pch = 20, cex = 0.5, xlim = c(0, lim), ylim = c(0, lim), col = "#0E2841",
                     xlab = expression(Expected~-log[10](P)), ylab = expression(Observed~-log[10](P)),
                     main = paste0("QQ: lambda = ", sprintf("%.3f", lambda_of(x$P))))
                abline(0, 1, col = "#C00000")
            }
            par(op); invisible(dev.off())
            plots <- c(plots, png_f)
        }
    }
}

per_set <- rbindlist(per_set); pairs <- rbindlist(pairs)
loci <- if (length(loci)) rbindlist(loci) else data.table(trait = character(), stratum = character(), set = character(),
    CHR = integer(), POS = integer(), REF = character(), ALT = character(), P = numeric(), BETA = numeric(), genome_wide = logical())
fwrite(per_set, paste0(opt$out_prefix, ".per_set.tsv"), sep = "\t", quote = FALSE, na = "NA")
fwrite(loci, paste0(opt$out_prefix, ".loci.tsv"), sep = "\t", quote = FALSE, na = "NA")
fwrite(pairs, paste0(opt$out_prefix, ".pairs.tsv"), sep = "\t", quote = FALSE, na = "NA")

# ---- the plain-language report ------------------------------------------------------------------------------
md <- c("# How much do the harmonization route and the association engine change the GWAS?",
        "",
        paste0("Four result sets (harmonization:engine): ", paste(sprintf("`%s` = %s", sets$label, sets$dir), collapse = "; "), "."),
        paste0("Compared test: `", opt$p_col, "` / `", opt$beta_col, "`. Genome-wide: P < ", opt$genome_wide,
               "; suggestive: P < ", opt$suggestive, ". Loci: the smallest P, then nothing else within ",
               opt$window, " bp. Variants matched on chromosome:position and their two alleles."),
        "")
for (t in traits) {
    md <- c(md, paste0("## Trait: ", t), "")
    for (s in unique(per_set[trait == t]$stratum)) {
        ps <- per_set[trait == t & stratum == s]
        md <- c(md, paste0("### ", if (s == "META") "All strata combined (fixed-effect meta-analysis)" else paste0("Stratum ", s)), "",
                "#### Is each result well calibrated, and how many loci does it find?", "",
                "| set | variants tested | inflation (lambda) | loci at P < 5e-8 | loci at P < 1e-6 | strongest variant |",
                "|---|---|---|---|---|---|")
        for (k in seq_len(nrow(ps)))
            md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s |", ps$set[k],
                if (ps$status[k] == "ok") ps$n_variants[k] else "no table",
                fmt(ps$lambda[k], 4), fmt(ps$n_loci_gw[k]), fmt(ps$n_loci_suggestive[k]),
                if (is.na(ps$top_variant[k])) "NA" else paste0(ps$top_variant[k], " (P = ", fmt(ps$top_p[k]), ")")))
        pp <- pairs[trait == t & stratum == s]
        if (nrow(pp)) {
            md <- c(md, "", "#### Do two sets find the same loci, with the same effect sizes?", "",
                    "| set A | set B | what differs | shared variants | loci at 5e-8: A / B / both | loci at 1e-6: A / B / both | effect-size slope (B on A) | correlation | same direction |",
                    "|---|---|---|---|---|---|---|---|---|")
            for (k in seq_len(nrow(pp)))
                md <- c(md, sprintf("| %s | %s | %s | %d | %d / %d / %d | %d / %d / %d | %s | %s | %s |",
                    pp$set_a[k], pp$set_b[k], pp$what_differs[k], pp$n_shared[k],
                    as.integer(pp$loci_gw_a[k]), as.integer(pp$loci_gw_b[k]), as.integer(pp$loci_gw_shared[k]),
                    as.integer(pp$loci_sugg_a[k]), as.integer(pp$loci_sugg_b[k]), as.integer(pp$loci_sugg_shared[k]),
                    fmt(pp$beta_slope_all[k]), fmt(pp$beta_r_all[k]),
                    if (is.na(pp$beta_sign_agree_all[k])) "NA" else sprintf("%.0f%%", 100 * pp$beta_sign_agree_all[k])))
            md <- c(md, "", "A correlation near 1 means the two sets rank and size the effects alike. The slope is an ordinary least-squares fit of B on A, so the noise in A's own estimates pulls it below 1 (regression dilution), most at variants with little signal and most between harmonizations, whose noise is not shared: read a slope below 1 as attenuation, not as B's effects being smaller, and prefer the slope among the variants with P < 1e-6 in either set (pairs.tsv). \"both\" counts the loci of A that have a locus of B within the window.")
        }
        png_f <- paste0(opt$out_prefix, ".", t, ".", s, ".png")
        if (png_f %in% plots) md <- c(md, "", paste0("Manhattan and QQ plots side by side: `", basename(png_f), "`"))
        md <- c(md, "")
    }
}
writeLines(md, paste0(opt$out_prefix, ".md"))
message("compare_2x2: ", length(traits), " trait(s), ", nrow(per_set), " set table(s), ", nrow(pairs), " pair(s), ",
        length(plots), " plot(s) -> ", opt$out_prefix, ".{per_set,loci,pairs}.tsv, .md")
