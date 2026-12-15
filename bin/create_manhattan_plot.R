#!/usr/bin/env Rscript
# Manhattan plot from ANY GWAS layout (Tractor-GENESIS, REGENIE, SAIGE, GENESIS, PLINK2, ...).
# Column handling lives in sumstats_utils.R, the choice of P column too (--p-col; P_JOINT first; P_TOTAL,
# and P_JOINT refused, on a pooled file whose '## P_JOINT=' line says Fisher's combination).
# Lambda GC is that of the plotted column, computed here; the title names the column and its lambda.
# A lambda file passed in (--lambda-gc) is printed for comparison, never used in its place.

suppressPackageStartupMessages({ library(data.table); library(argparse) })

# the helper next to this script first (a copy of bin/ elsewhere on PATH is not this script's), then PATH
.this_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) ".")
.helper <- file.path(.this_dir, "sumstats_utils.R"); if (!file.exists(.helper)) .helper <- Sys.which("sumstats_utils.R")
if (!nzchar(.helper) || !file.exists(.helper)) stop("sumstats_utils.R not found next to this script or on PATH")
source(.helper)

parser <- ArgumentParser(description = "Manhattan plot")
parser$add_argument("--sumstats", required = TRUE, help = "Summary statistics file, any layout (plain or .gz)")
parser$add_argument("--lambda-gc", required = FALSE, help = "Lambda GC file from elsewhere (LAMBDA_GC): printed for comparison, never used in place of the lambda computed here")
parser$add_argument("--output-prefix", required = TRUE, help = "Output prefix")
parser$add_argument("--title", default = "Manhattan plot", help = "Plot title")
parser$add_argument("--genome-wide", type = "double", default = 5e-8, help = "Genome-wide significance threshold")
parser$add_argument("--suggestive", type = "double", default = 1e-5, help = "Suggestive threshold")
parser$add_argument("--p-col", "--p-column", dest = "p_col", default = NULL,
                    help = paste("P column to plot, e.g. P_AMR for an ancestry-specific Tractor test (exact name, else ignoring case);",
                                 "that column only, no --per-ancestry panels [default: P_JOINT, else P / PVAL / P_VALUE / PVALUE /",
                                 "p.value / Score.pval / ... / LOG10P; P_TOTAL first, and P_JOINT refused, when the file's",
                                 "'## P_JOINT=' line says it is Fisher's combination]"))
parser$add_argument("--per-ancestry", action = "store_true", default = FALSE,
                    help = "Tractor-GENESIS: also draw one panel per ancestry-specific P_<anc>")
parser$add_argument("--label-top", type = "integer", default = 10, help = "Label this many lead variants")
args <- parser$parse_args()

cat("Reading", args$sumstats, "\n")
ss <- read_sumstats_std(args$sumstats, p_col = args$p_col)
fmt <- attr(ss, "source_format"); p_col <- attr(ss, "p_col")
cat("Detected format:", fmt, "|", nrow(ss), "variants\n")
cat("P column: ", p_col, if (isTRUE(attr(ss, "fisher_p_joint"))) " (P_JOINT in this file is Fisher's combination, descriptive: not used)",
    if (isTRUE(attr(ss, "p_joint_not_tested"))) " (P_JOINT in this file was not tested: SURVIVAL_RELATEDNESS=spagrm)", "\n", sep = "")
if (nrow(ss) == 0) stop("No P values in (0, 1] in column ", p_col)

# Lambda GC of the plotted column (as in create_qq_plot.R); a file passed in is printed, not used
lambda_gc <- lambda_of(ss$P)
cat("Lambda GC (", p_col, "): ", round(lambda_gc, 4), "\n", sep = "")
if (!is.null(args$lambda_gc) && file.exists(args$lambda_gc)) {
    cat("Lambda GC passed in (", args$lambda_gc, "; not used): ", describe_lambda_file(args$lambda_gc), "\n", sep = "")
}
# the title names the column and its lambda
title_for <- function(title, col, lambda) sprintf("%s  (%s, lambda GC = %.3f)", title, col, lambda)

# ---- plotting (base graphics, no qqman dependency) -------------------------
manhattan_base <- function(d, pcol = "P", main = "", gw = 5e-8, sug = 1e-5, label_top = 10) {
    d <- d[!is.na(get(pcol)) & get(pcol) > 0]
    d[, logp := -log10(get(pcol))]
    setorder(d, CHR, POS)
    chr_len <- d[, .(len = max(POS)), by = CHR][order(CHR)]
    chr_len[, offset := cumsum(as.numeric(shift(len, fill = 0)))]
    d <- merge(d, chr_len[, .(CHR, offset)], by = "CHR")
    d[, x := POS + offset]
    centers <- d[, .(x = mean(range(x))), by = CHR]
    cols <- ifelse(d$CHR %% 2 == 1, "#1565C0", "#90CAF9")
    ymax <- max(c(d$logp, -log10(gw)), na.rm = TRUE) * 1.08
    plot(d$x, d$logp, pch = 20, cex = 0.5, col = cols, xaxt = "n", xlab = "Chromosome",
         ylab = expression(-log[10](P)), main = main, ylim = c(0, ymax), bty = "l")
    lab <- ifelse(centers$CHR == 23, "X", ifelse(centers$CHR == 24, "Y", ifelse(centers$CHR == 25, "MT", centers$CHR)))
    axis(1, at = centers$x, labels = lab, cex.axis = 0.8, las = 2)
    abline(h = -log10(gw), col = "red", lty = 2); abline(h = -log10(sug), col = "blue", lty = 3)
    if (label_top > 0) {
        leads <- loci_from_sumstats(d[, .(CHR, POS, ID, P = get(pcol))], p_threshold = gw, window_kb = 500,
                                    fallback_threshold = sug, max_loci = label_top)
        if (nrow(leads)) {
            leads <- merge(leads, d[, .(CHR, POS, x, logp)], by = c("CHR", "POS"))
            points(leads$x, leads$logp, pch = 18, col = "#D32F2F", cex = 1.2)
            text(leads$x, leads$logp, labels = leads$ID, pos = 3, cex = 0.6, offset = 0.4)
        }
    }
}

# panels: the P column, then (--per-ancestry, Tractor-GENESIS / pooled, no --p-col) one per P_<anc>
panels <- list(list(col = "P", title = title_for(args$title, p_col, lambda_gc)))
if (args$per_ancestry && !is.null(args$p_col)) {
    cat("--per-ancestry: not with --p-col; plotting", p_col, "only\n")
} else if (args$per_ancestry && fmt %in% c("tractor_genesis", "pooled_ivw")) {
    for (a in ancestries_in_sumstats(ss)) {
        pc <- paste0("P_", a)
        if (pc %in% names(ss)) panels[[length(panels) + 1]] <- list(
            col = pc, title = title_for(sprintf("%s - %s background (Tractor)", args$title, a), pc, lambda_of(ss[[pc]])))
    }
}
draw_all <- function() {
    if (length(panels) > 1) par(mfrow = c(length(panels), 1), mar = c(4, 4.5, 3, 1))
    for (p in panels) manhattan_base(copy(ss), p$col, p$title, args$genome_wide, args$suggestive, args$label_top)
}

h <- 600 * length(panels)
png(paste0(args$output_prefix, ".manhattan.png"), width = 1400, height = h, res = 110); draw_all(); invisible(dev.off())
pdf(paste0(args$output_prefix, ".manhattan.pdf"), width = 13, height = h / 110); draw_all(); invisible(dev.off())
cat("Manhattan plot written:", paste0(args$output_prefix, ".manhattan.{png,pdf}"), "\n")
