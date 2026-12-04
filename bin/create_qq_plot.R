#!/usr/bin/env Rscript
# QQ plot from ANY GWAS layout. Column handling lives in sumstats_utils.R, the choice of P column too
# (--p-col; P_JOINT first; P_TOTAL, and P_JOINT refused, on a pooled file whose '## P_JOINT=' line says
# Fisher's combination). Lambda GC is that of the plotted column, computed here and written to
# <prefix>.lambda.txt and <prefix>.lambda.tsv (p_col, lambda_gc, n_p; STEP 2 of the SLURM path collects
# them); a lambda file passed in (--lambda-gc) is printed for comparison, never used in its place.
# For Tractor-GENESIS files, --per-ancestry overlays the per-ancestry P_<anc> tests with their own lambda.

suppressPackageStartupMessages({ library(data.table); library(argparse) })

# the helper next to this script first (a copy of bin/ elsewhere on PATH is not this script's), then PATH
.this_dir <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) ".")
.helper <- file.path(.this_dir, "sumstats_utils.R"); if (!file.exists(.helper)) .helper <- Sys.which("sumstats_utils.R")
if (!nzchar(.helper) || !file.exists(.helper)) stop("sumstats_utils.R not found next to this script or on PATH")
source(.helper)

parser <- ArgumentParser(description = "QQ plot")
parser$add_argument("--sumstats", required = TRUE, help = "Summary statistics file, any layout (plain or .gz)")
parser$add_argument("--lambda-gc", required = FALSE, help = "Lambda GC file from elsewhere (LAMBDA_GC): printed for comparison, never used in place of the lambda computed here")
parser$add_argument("--p-col", "--p-column", dest = "p_col", default = NULL,
                    help = paste("P column to plot, e.g. P_EUR (exact name, else ignoring case); that column only, no",
                                 "--per-ancestry overlay [default: P_JOINT, else P / PVAL / P_VALUE / PVALUE / p.value /",
                                 "Score.pval / ... / LOG10P; P_TOTAL first, and P_JOINT refused, when the file's",
                                 "'## P_JOINT=' line says it is Fisher's combination]"))
parser$add_argument("--output-prefix", required = TRUE, help = "Output prefix")
parser$add_argument("--title", default = "QQ plot", help = "Plot title")
parser$add_argument("--per-ancestry", action = "store_true", default = FALSE,
                    help = "Tractor-GENESIS: overlay the per-ancestry P_<anc> tests, each with its own lambda")
parser$add_argument("--max-points", type = "integer", default = 200000, help = "Thin the dense low end for speed")
args <- parser$parse_args()

cat("Reading", args$sumstats, "\n")
ss <- read_sumstats_std(args$sumstats, p_col = args$p_col)
fmt <- attr(ss, "source_format"); p_col <- attr(ss, "p_col")
cat("Detected format:", fmt, "|", nrow(ss), "variants\n")
cat("P column: ", p_col, if (isTRUE(attr(ss, "fisher_p_joint"))) " (P_JOINT in this file is Fisher's combination, descriptive: not used)",
    if (isTRUE(attr(ss, "p_joint_not_tested"))) " (P_JOINT in this file was not tested: SURVIVAL_RELATEDNESS=spagrm)", "\n", sep = "")

p_values <- ss$P   # in (0, 1]: read_sumstats_std drops the rest
if (length(p_values) == 0) stop("No P values in (0, 1] in column ", p_col)

# Lambda GC of the plotted column: the median of the P values as 1-df chi-square, over its null
# median (lambda_of, sumstats_utils.R). Always this one: a lambda passed in (--lambda-gc) is printed
# next to it, never put in its place (it used to overwrite this one, so the plot could show another
# column's lambda).
lambda_gc <- lambda_of(p_values)
if (!is.finite(lambda_gc)) stop("lambda GC is not finite for column ", p_col)
writeLines(format(lambda_gc, digits = 6), paste0(args$output_prefix, ".lambda.txt"))
# and with its column and count, for the tables that collect lambdas (STEP 2 of the SLURM path)
writeLines(c("p_col\tlambda_gc\tn_p", paste(p_col, format(lambda_gc, digits = 6), length(p_values), sep = "\t")),
           paste0(args$output_prefix, ".lambda.tsv"))
cat("Lambda GC (", p_col, ", ", length(p_values), " P values): ", round(lambda_gc, 4), " -> ", args$output_prefix, ".lambda.txt\n", sep = "")
if (!is.null(args$lambda_gc) && file.exists(args$lambda_gc)) {
    cat("Lambda GC passed in (", args$lambda_gc, "; not used): ", describe_lambda_file(args$lambda_gc), "\n", sep = "")
}

qq_points <- function(p, max_points) {
    p <- sort(p[!is.na(p) & p > 0 & p <= 1]); n <- length(p)
    obs <- -log10(p); exp <- -log10(ppoints(n))
    lo <- -log10(qbeta(0.975, 1:n, n:1)); hi <- -log10(qbeta(0.025, 1:n, n:1))
    keep <- if (n > max_points) sort(unique(c(1:min(n, 20000), round(seq(1, n, length.out = max_points))))) else seq_len(n)
    data.table(exp = exp[keep], obs = obs[keep], lo = lo[keep], hi = hi[keep])
}

# series: the P column, then (--per-ancestry, Tractor-GENESIS / pooled, no --p-col) one per P_<anc>
series <- list(list(name = p_col, p = p_values, col = "#1565C0"))
if (args$per_ancestry && !is.null(args$p_col)) {
    cat("--per-ancestry: not with --p-col; plotting", p_col, "only\n")
} else if (args$per_ancestry && fmt %in% c("tractor_genesis", "pooled_ivw")) {
    pal <- c("#D32F2F", "#2E7D32", "#F9A825", "#6A1B9A", "#00838F")
    for (i in seq_along(ancestries_in_sumstats(ss))) {
        a <- ancestries_in_sumstats(ss)[i]; pc <- paste0("P_", a)
        if (pc %in% names(ss)) series[[length(series) + 1]] <- list(name = paste0(a, " background"), p = ss[[pc]], col = pal[(i - 1) %% length(pal) + 1])
    }
}

# the title names the column and its lambda
main <- sprintf("%s  (%s, lambda GC = %.3f)", args$title, p_col, lambda_gc)

draw <- function() {
    pts <- lapply(series, function(s) qq_points(s$p, args$max_points))
    xmax <- max(sapply(pts, function(q) max(q$exp))); ymax <- max(sapply(pts, function(q) max(q$obs)))
    plot(NA, xlim = c(0, xmax), ylim = c(0, ymax * 1.05), xlab = expression(Expected ~ -log[10](P)),
         ylab = expression(Observed ~ -log[10](P)), main = main, bty = "l")
    q0 <- pts[[1]]; polygon(c(q0$exp, rev(q0$exp)), c(q0$lo, rev(q0$hi)), col = "grey88", border = NA)
    abline(0, 1, col = "red", lty = 2)
    for (i in seq_along(series)) points(pts[[i]]$exp, pts[[i]]$obs, pch = 20, cex = 0.6, col = series[[i]]$col)
    if (length(series) > 1) {
        legend("topleft", bty = "n", pch = 20, col = sapply(series, `[[`, "col"),
               legend = sprintf("%s (lambda %.3f)", sapply(series, `[[`, "name"), sapply(series, function(s) lambda_of(s$p))))
    }
}

png(paste0(args$output_prefix, ".qq.png"), width = 800, height = 800, res = 110); draw(); invisible(dev.off())
pdf(paste0(args$output_prefix, ".qq.pdf"), width = 7, height = 7); draw(); invisible(dev.off())
cat("QQ plot written:", paste0(args$output_prefix, ".qq.{png,pdf}"), "; lambda GC =", round(lambda_gc, 4), "\n")
