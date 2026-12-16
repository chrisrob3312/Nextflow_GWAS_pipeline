# simstudy/comparators/gmmat.R: GMMAT generalized linear mixed model score test (cmp.gmmat.strat / .mega)
# ============================================================================
# quant, mrd (gaussian) and binary (binomial, logit). The null model has the dataset's pedigree GRM as kinship matrix.
#   GMMAT::glmmkin(fixed = y ~ covariates, data, kins = <GRM, dimnames = id>, id = "IID", family = gaussian(link =
#                  "identity") | binomial(link = "logit"))                                       (R/glmmkin.R)
#   GMMAT::glmm.score(obj, infile = <PLINK prefix>, outfile, MAF.range = c(0, 0.5), miss.cutoff = 1, ncores = 1)
#       (R/glmm.score.R: a prefix whose .bed / .bim / .fam exist is read as a PLINK fileset; output columns
#        SNP CHR ... N AF SCORE VAR PVAL; A1 = the first allele of the .bim = ALT, AF = its frequency: the score is
#        for ALT. Samples of the .fam that are not in the null model are skipped.)
# Effect: the one-step estimate SCORE / VAR with SE 1 / sqrt(VAR), as GMMAT's own glmm.score.meta() pools them.
# Status: NOT executed here (GMMAT is not installed); the parser is unit-tested on a canned table. UNVERIFIED: the
# column names of the PLINK-input result in the installed version (the parser needs SNP, N, AF, SCORE, VAR, PVAL).
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("gmmat", function() { p <- cmp_pkg_probe("gmmat", "GMMAT"); if (p$status == "installed") p$detail <- "glmmkin=yes;glmm.score=yes"; p })

# cmp_gmmat_null(ds, ph, keep, pooling): the glmmkin null model of the analysed people (shared with Tractor-Mix)
cmp_gmmat_null <- function(ds, ph, keep, pooling = "mega") {
    d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(pooling, "mega")); cov <- attr(d, "covars")
    grm <- as.matrix(ss_read_grm(ds)[keep, keep]); dimnames(grm) <- list(d$IID, d$IID)
    f <- stats::as.formula(paste("y ~", if (length(cov)) paste0("`", cov, "`", collapse = " + ") else "1"))
    GMMAT::glmmkin(fixed = f, data = as.data.frame(d), kins = grm, id = "IID", family = if (ph$type == "binary") stats::binomial(link = "logit") else stats::gaussian(link = "identity"), verbose = FALSE)
}
# cmp_parse_gmmat(file): a glmm.score() table -> the standard columns
cmp_parse_gmmat <- function(file) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "NaN"))
    miss <- setdiff(c("SNP", "N", "AF", "SCORE", "VAR", "PVAL"), names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not a GMMAT glmm.score table?)")
    v <- as.numeric(d$VAR); v[!is.na(v) & v <= 0] <- NA_real_
    data.table::data.table(variant_id = as.character(d$SNP), beta = as.numeric(d$SCORE) / v, se = 1 / sqrt(v), stat = as.numeric(d$SCORE) / sqrt(v), df = 1, p = as.numeric(d$PVAL), p_base = as.numeric(d$PVAL),
        n = as.integer(d$N), mac = 2 * d$N * pmin(d$AF, 1 - d$AF))
}
ss_cmp_gmmat <- function(ds, trait, mode, args) {
    no <- cmp_require("gmmat"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "GMMAT has no time-to-event model"))
    bfile <- cmp_plink(ds, args)
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        obj <- cmp_gmmat_null(ds, ph, keep, args$pooling %||% "mega"); out <- file.path(args$tmpdir, paste0("gmmat_", s, ".score.txt"))
        GMMAT::glmm.score(obj, infile = bfile, outfile = out, MAF.range = c(0, 0.5), miss.cutoff = 1, ncores = 1)
        r <- cmp_parse_gmmat(cmp_need_file(out, "GMMAT glmm.score"))
        r[, rule_other := cmp_kv(grm = "pedigree", input = "hardcall", version = ss_cmp_probe("gmmat")$version)]
        r
    })
}
