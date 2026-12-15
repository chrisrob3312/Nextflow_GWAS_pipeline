#!/usr/bin/env Rscript
# ============================================================================
# sumstats_utils.R - ONE place that knows every GWAS output layout
# ============================================================================
# Source from any R script in bin/:
#     source(file.path(<this script's directory>, "sumstats_utils.R"))   (the plot scripts)
#     source(Sys.which("sumstats_utils.R"))                              (Nextflow inline scripts: bin/ is on PATH)
# It sources bin/sumstats_io.R (the "## key=value" lines of a table) from its own directory.
#
# read_sumstats_std(path, p_col = NULL) returns a data.table with STANDARD columns
#     CHR   integer (1-22, X=23, Y=24, MT=25)      CHR_RAW  original label
#     POS   integer
#     ID    character (falls back to CHR:POS)
#     P     numeric  (from the column resolve_p_col() chose: P_JOINT | P | Score.pval | p.value | ... |
#                     LOG10P, a -log10 column converted; P_TOTAL on a pooled file whose P_JOINT is Fisher's)
#     LOG10P numeric
#     BETA, SE, EA, OA, AF, N        when present
#     BETA_<anc>, SE_<anc>, P_<anc>, MAC_<anc>, P_HET, I2   when present (Tractor-GENESIS)
# and attributes
#     source_format   tractor_genesis | regenie | saige | genesis | plink2 | spacox | bolt | mr_mega | pooled_ivw | generic
#     p_col           the file's column P was taken from (say it wherever P is shown)
#     fisher_p_joint  TRUE when the file's "## P_JOINT=" line says its P_JOINT is Fisher's combination
#     p_joint_not_tested  TRUE when that line says P_JOINT was not tested (SURVIVAL_RELATEDNESS=spagrm, 2 Dec 2026):
#                     P_TOTAL is used, as on the pooled file
#     meta            the file's leading "## key=value" lines
#
# Layouts handled:
#   Tractor-GENESIS : CHR POS ID REF ALT N STAT_JOINT DF_JOINT P_JOINT BETA_<anc> SE_<anc> Z_<anc> P_<anc> MAC_<anc> Q_HET P_HET I2
#                     (+ BETA_TOTAL SE_TOTAL P_TOTAL, the total-dose test; docs/SUMSTATS_SCHEMA.md)
#   pooled strata   : POOLED.ivw_descriptive (bin/meta_analyze_strata.R): N_STRATA, P_TOTAL, P_JOINT = Fisher
#   REGENIE         : CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P
#   SAIGE           : CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 N BETA SE Tstat var p.value
#   GENESIS         : variant.id chr pos allele.index n.obs freq MAC Score Score.SE Score.Stat Score.pval Est Est.SE
#   PLINK2 glm      : #CHROM POS ID REF ALT A1 TEST OBS_CT BETA/OR SE T_STAT/Z_STAT P
#   SPA-Cox         : CHR POS MarkerID ... p.value
#   BOLT-LMM        : SNP CHR BP ALLELE1 ALLELE0 A1FREQ BETA SE P_BOLT_LMM
#   MR-MEGA / IVW   : MarkerName/ID chromosome/CHR position/POS ... P-value_association / P_JOINT
# ============================================================================

suppressPackageStartupMessages(library(data.table))

# sumstats_meta(), sumstats_p_joint_is_fisher() (bin/sumstats_io.R): from the directory this file is
# sourced from (source()'s "ofile"), else from next to sumstats_utils.R on PATH
.sumstats_io_path <- function() {
    for (i in rev(seq_len(sys.nframe()))) {
        f <- get0("ofile", envir = sys.frame(i), inherits = FALSE)
        if (is.character(f) && length(f) == 1 && grepl("sumstats_utils\\.R$", f) && file.exists(f))
            return(file.path(dirname(normalizePath(f)), "sumstats_io.R"))
    }
    w <- Sys.which("sumstats_utils.R")
    if (nzchar(w)) return(file.path(dirname(normalizePath(w)), "sumstats_io.R"))
    "sumstats_io.R"
}
if (!file.exists(.sumstats_io_path())) stop("sumstats_utils.R needs bin/sumstats_io.R next to it (looked for ", .sumstats_io_path(), ")")
source(.sumstats_io_path(), local = environment())

chr_to_num <- function(x) {
    x <- toupper(sub("^CHR", "", as.character(x), ignore.case = TRUE))
    x[x == "X"] <- "23"; x[x == "Y"] <- "24"; x[x %in% c("MT", "M")] <- "25"; x[x == "XY"] <- "26"
    suppressWarnings(as.integer(x))
}

.pick_col <- function(nm, candidates) {
    # exact (case-insensitive) match, in candidate priority order
    low <- tolower(nm)
    for (c in candidates) { i <- match(tolower(c), low); if (!is.na(i)) return(nm[i]) }
    NA_character_
}

detect_sumstats_format <- function(nm) {
    if ("N_STRATA" %in% nm && "P_JOINT" %in% nm) return("pooled_ivw")
    if ("P_JOINT" %in% nm && any(grepl("^BETA_[A-Za-z0-9]+$", nm))) return("tractor_genesis")
    if ("LOG10P" %in% nm && ("GENPOS" %in% nm || "CHROM" %in% nm)) return("regenie")
    if ("Score.pval" %in% nm) return("genesis")
    if ("p.value" %in% nm && "MarkerID" %in% nm && any(grepl("eventTime|Surv", nm, ignore.case = TRUE))) return("spacox")
    if ("p.value" %in% nm && "MarkerID" %in% nm) return("saige")
    if ("#CHROM" %in% nm && "P" %in% nm) return("plink2")
    if ("P_BOLT_LMM" %in% nm) return("bolt")
    if (any(grepl("P-value_association", nm))) return("mr_mega")
    "generic"
}

# ---- the P column (CP-14; the pooled file's rule, 30 Nov 2026) --------------
# Single-P names of the layouts, in priority order (not by position in the file), then -log10 P columns
.P_NAMES <- c("P", "PVAL", "P_VALUE", "PVALUE", "pvalue", "p_value", "p.value", "P-value", "Score.pval",
              "P_META", "P_BOLT_LMM", "P-value_association", "Pvalue")
.LOG10P_NAMES <- c("LOG10P", "LOG10_P", "neglog10_pval", "-log10P")

is_log10p_col <- function(x) grepl("log10", x, ignore.case = TRUE)

# the P-like columns of a header (for messages)
p_columns_in <- function(nm)
    nm[grepl("^P(_|$)|PVAL|LOG10", nm, ignore.case = TRUE) | tolower(nm) %in% tolower(c(.P_NAMES, .LOG10P_NAMES))]

# resolve_p_col(nm, requested, fisher): the P column to use.
#   requested (--p-col): that column, exactly, else ignoring case; a name that is not there stops,
#     listing the P columns there are.
#   otherwise P_JOINT (the Tractor joint test) first, then the single-P names above, then a -log10 P
#     column (REGENIE LOG10P); none of them stops.
#   fisher = TRUE: the file's "## P_JOINT=" line says its P_JOINT is Fisher's combination of the strata's
#     P_JOINT (the pooled table, bin/meta_analyze_strata.R: descriptive, not a test). P_TOTAL (the pooled
#     total-dose test) then takes P_JOINT's place, P_JOINT is never chosen, and an explicit P_JOINT is refused.
#   untested = TRUE (2 Dec 2026): the "## P_JOINT=" line says P_JOINT was not tested (SURVIVAL_RELATEDNESS=spagrm: the Tractor
#     terms are NA); P_TOTAL then takes P_JOINT's place as with fisher, and an explicit P_JOINT is refused.
resolve_p_col <- function(nm, requested = NULL, fisher = FALSE, untested = FALSE) {
    if (!is.null(requested) && nzchar(requested)) {
        hit <- c(nm[nm == requested], nm[toupper(nm) == toupper(requested)])
        if (length(hit) == 0) stop("--p-col ", requested, " is not a column (P columns: ", paste(p_columns_in(nm), collapse = ", "), ")")
        if (fisher && toupper(hit[1]) == "P_JOINT")
            stop("--p-col P_JOINT: in this file P_JOINT is Fisher's combination of the strata's P_JOINT (descriptive, ",
                 "its '## P_JOINT=' line), not a test; use P_TOTAL, the pooled total-dose test")
        if (untested && toupper(hit[1]) == "P_JOINT")
            stop("--p-col P_JOINT: in this file P_JOINT was not tested (its '## P_JOINT=' line: SURVIVAL_RELATEDNESS=spagrm, ",
                 "the Tractor terms are NA); use P_TOTAL, the SPAGRM total-dose test")
        return(hit[1])
    }
    hit <- .pick_col(nm, c(if (fisher || untested) "P_TOTAL" else "P_JOINT", .P_NAMES, .LOG10P_NAMES))
    if (!is.na(hit)) return(hit)
    if (fisher) stop("No P column to use: P_JOINT here is Fisher's combination (descriptive) and there is no P_TOTAL, ",
                     "P, PVALUE, P_VALUE, p.value, Score.pval, ... or LOG10P")
    stop("Could not detect the P-value column (looked for P_JOINT, P, PVAL, P_VALUE, PVALUE, p.value, Score.pval, ",
         "P_META, P_BOLT_LMM, P-value_association, LOG10P; or pass --p-col)")
}

# ---- the reader ------------------------------------------------------------
# path: plain or .gz (read through zcat, path quoted); the leading "## key=value" lines are skipped.
# p_col: --p-col, or NULL for the default (resolve_p_col, with the file's own Fisher line).
read_sumstats_std <- function(path, p_col = NULL, drop_invalid = TRUE) {
    if (!file.exists(path)) stop("No such file: ", path)
    meta <- sumstats_meta(path)
    fisher <- sumstats_p_joint_is_fisher(meta)
    untested <- sumstats_p_joint_not_tested(meta)      # SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026)
    skip <- if (length(meta) > 0) length(meta) else "__auto__"
    dt <- if (grepl("\\.b?gz$", path)) fread(cmd = paste("zcat", shQuote(path)), skip = skip) else fread(path, skip = skip)
    nm <- names(dt)
    fmt <- detect_sumstats_format(nm)

    chr <- .pick_col(nm, c("CHR", "CHROM", "#CHROM", "chr", "chromosome", "Chromosome"))
    pos <- .pick_col(nm, c("POS", "GENPOS", "BP", "pos", "position", "Position", "base_pair_location"))
    id  <- .pick_col(nm, c("ID", "SNP", "MarkerID", "variant_id", "variant.id", "rsid", "RSID", "MarkerName", "SNPID"))
    beta <- .pick_col(nm, c("BETA", "beta", "Est", "Effect", "b", "BETA_META", "beta_0"))
    se   <- .pick_col(nm, c("SE", "se", "Est.SE", "StdErr", "SE_META", "se_0"))
    ea   <- .pick_col(nm, c("ALT", "ALLELE1", "A1", "Allele2", "EA", "effect_allele", "allele.index"))
    oa   <- .pick_col(nm, c("REF", "ALLELE0", "A2", "Allele1", "OA", "other_allele"))
    af   <- .pick_col(nm, c("A1FREQ", "AF_Allele2", "freq", "EAF", "AF", "MAF", "A1_FREQ"))
    n    <- .pick_col(nm, c("N", "n", "n.obs", "OBS_CT", "N_total", "Nsample"))

    if (is.na(chr) || is.na(pos)) stop("Could not detect required columns (CHR / CHROM, POS / BP) in ", path,
                                       " (have: ", paste(head(nm, 15), collapse = ", "), ")")
    pc <- resolve_p_col(nm, p_col, fisher, untested)

    pv <- suppressWarnings(as.numeric(dt[[pc]]))
    P <- if (is_log10p_col(pc)) 10^(-pv) else pv
    out <- data.table(CHR_RAW = as.character(dt[[chr]]), POS = suppressWarnings(as.integer(dt[[pos]])), P = P)
    out[, CHR := chr_to_num(CHR_RAW)]
    out[, ID := if (!is.na(id)) as.character(dt[[id]]) else paste0(CHR_RAW, ":", POS)]
    out[, LOG10P := -log10(P)]
    if (!is.na(beta)) out[, BETA := suppressWarnings(as.numeric(dt[[beta]]))]
    if (!is.na(se))   out[, SE := suppressWarnings(as.numeric(dt[[se]]))]
    if (!is.na(ea))   out[, EA := as.character(dt[[ea]])]
    if (!is.na(oa))   out[, OA := as.character(dt[[oa]])]
    if (!is.na(af))   out[, AF := suppressWarnings(as.numeric(dt[[af]]))]
    if (!is.na(n))    out[, N := suppressWarnings(as.numeric(dt[[n]]))]

    # Tractor-GENESIS / pooled per-ancestry columns, carried through unchanged (P_JOINT is not: it is P, or,
    # on the pooled file, Fisher's combination, which no plot shows)
    anc_cols <- grep("^(BETA|SE|Z|P|MAC|I2_STRATA|N_STRATA)_[A-Za-z0-9]+$", nm, value = TRUE)
    anc_cols <- setdiff(anc_cols, c("P_JOINT", "P_META", "BETA_META", "SE_META", "P_HET", "P_BOLT_LMM", "P_VALUE"))
    for (cc in anc_cols) out[[cc]] <- dt[[cc]]
    for (cc in intersect(c("P_HET", "I2", "Q_HET", "STAT_JOINT", "DF_JOINT"), nm)) out[[cc]] <- dt[[cc]]

    setcolorder(out, c("CHR", "POS", "ID", "P", "LOG10P", "CHR_RAW"))
    if (drop_invalid) out <- out[!is.na(P) & P > 0 & P <= 1 & !is.na(CHR) & !is.na(POS)]
    setattr(out, "source_format", fmt)
    setattr(out, "p_col", pc)
    setattr(out, "fisher_p_joint", fisher)
    setattr(out, "p_joint_not_tested", untested)
    setattr(out, "meta", meta)
    out
}

# the ancestry backgrounds of a Tractor-GENESIS / pooled table (BETA_<anc>; BETA_TOTAL, the total-dose
# effect, and BETA_META are not backgrounds)
ancestries_in_sumstats <- function(x)
    setdiff(sub("^BETA_", "", grep("^BETA_[A-Za-z0-9]+$", names(x), value = TRUE)), c("TOTAL", "META"))

# genomic-control lambda of a P column: the median of the P values in (0, 1] as 1-df chi-square, over its null median
lambda_of <- function(p) {
    p <- p[!is.na(p) & p > 0 & p <= 1]
    median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
}

read_lambda <- function(path) {
    # LAMBDA_GC writes "lambda_gc<TAB>1.03"; also accept a bare number
    if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NA_real_)
    lines <- readLines(path, warn = FALSE)
    hit <- grep("lambda", lines, ignore.case = TRUE, value = TRUE)
    if (length(hit)) {
        v <- suppressWarnings(as.numeric(regmatches(hit[1], regexpr("[0-9]+\\.?[0-9]*(e[-+]?[0-9]+)?$", hit[1]))))
        if (!is.na(v)) return(v)
    }
    suppressWarnings(as.numeric(trimws(lines[1])))
}

# a lambda file passed in, for printing next to the lambda computed here (never used in its place):
# its value, and its P column when it names one (LAMBDA_GC writes "p_col<TAB>...")
describe_lambda_file <- function(path) {
    v <- read_lambda(path)
    pc <- grep("^p_col\t", readLines(path, warn = FALSE), value = TRUE)
    paste0(format(v, digits = 4), if (length(pc)) paste0(" (", sub("^p_col\t", "", pc[1]), ")") else "")
}

# Standardised, loci-only table from a GWAS_FILTER "significant" file or any sumstats:
# one row per independent locus (greedy, window_kb), lead variant by P
loci_from_sumstats <- function(x, p_threshold = 5e-8, window_kb = 500, fallback_threshold = 1e-5, max_loci = 50) {
    sig <- x[P < p_threshold]
    if (nrow(sig) == 0) sig <- x[P < fallback_threshold]
    sig <- sig[order(P)]
    w <- window_kb * 1000L; loci <- list()
    while (nrow(sig) > 0 && length(loci) < max_loci) {
        lead <- sig[1]
        loci[[length(loci) + 1]] <- lead[, .(CHR, POS, ID, P, start = pmax(1L, POS - w), end = POS + w)]
        sig <- sig[!(CHR == lead$CHR & abs(POS - lead$POS) <= w)]
    }
    rbindlist(loci)
}
