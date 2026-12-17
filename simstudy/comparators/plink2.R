# simstudy/comparators/plink2.R: PLINK 2 --glm, the plain regression that ignores relatedness (cmp.plink2.strat / .mega)
# ============================================================================
# Linear regression for quant and mrd, logistic regression with Firth fallback for binary; no time to event. Relatives
# are NOT modelled: in a cell with families this comparator is expected to give too many false positives (a planted
# fault), and it runs there on purpose.
# Options, all from `plink2 --help glm` / `--help covar-variance-standardize` (PLINK v2.00a6):
#   --glm omit-ref hide-covar firth-fallback allow-no-covars cols=...   omit-ref: the tested allele (A1) is ALT, not the
#         minor allele; firth-fallback: "logistic regression, followed by Firth regression whenever the logistic
#         regression fails to converge" (the FIRTH? column says which); cols: 'beta' = the log odds, not the odds ratio
#   --1                              case / control coded 0 / 1 instead of 1 / 2
#   --covar-variance-standardize     plink2 refuses covariates on very different scales otherwise
# Status: executed for real in tests/cmp/test_real_tools.R (plink2 is on this machine).
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("plink2", function() {
    p <- ss_find_tool("plink2"); if (is.na(p)) return(cmp_probe_result("plink2", detail = "plink2 is not on PATH (or SS_TOOL_PLINK2)"))
    v <- cmp_capture(p, "--version")
    cmp_probe_result("plink2", p, sub("^PLINK v?([^ ]+).*$", "\\1", v[1]), detail = "glm=yes")
})

# cmp_parse_plink2_glm(file): a .glm.linear / .glm.logistic.hybrid / .glm.firth table written with
# cols=chrom,pos,ref,alt,a1count,a1freq,firth,test,nobs,beta,se,tz,p,err -> variant_id beta se stat p n mac rule_firth
# status. Only TEST == ADD rows. A1 must be ALT (omit-ref); a row whose A1 is REF is turned round.
cmp_parse_plink2_glm <- function(file) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "nan", "."), colClasses = list(character = c("ID", "A1")))
    need <- c("ID", "A1", "TEST", "OBS_CT", "BETA", "SE", "P"); miss <- setdiff(need, names(d))
    if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (is it a --glm table written with cols=...beta...?)")
    d <- d[TEST == "ADD"]
    stat <- if ("T_STAT" %in% names(d)) d$T_STAT else if ("Z_STAT" %in% names(d)) d$Z_STAT else if ("T_OR_Z_STAT" %in% names(d)) d$T_OR_Z_STAT else d$BETA / d$SE
    err <- if ("ERRCODE" %in% names(d)) as.character(d$ERRCODE) else rep(".", nrow(d)); err[is.na(err)] <- "."
    ac <- if ("A1_CT" %in% names(d)) as.numeric(d$A1_CT) else NA_real_
    data.table::data.table(variant_id = d$ID, beta = cmp_orient(as.numeric(d$BETA), d$A1), se = as.numeric(d$SE), stat = ifelse(d$A1 == "A", 1, -1) * as.numeric(stat),
        p = as.numeric(d$P), n = as.integer(d$OBS_CT), mac = pmin(ac, 2 * d$OBS_CT - ac), df = 1,
        rule_firth = if ("FIRTH?" %in% names(d)) as.integer(d[["FIRTH?"]] == "Y") else NA_integer_,
        status = ifelse(is.na(d$P), paste0("failed:plink2_", ifelse(err == ".", "NA", err)), "ok"))
}

ss_cmp_plink2 <- function(ds, trait, mode, args) {
    no <- cmp_require("plink2"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "plink2 --glm has no time-to-event model"))
    plink2 <- ss_find_tool("plink2")
    pg <- if (cmp_flag(args$dosage)) cmp_pgen_dosage(ds, args) else NULL
    geno <- if (is.null(pg)) c("--bfile", cmp_plink(ds, args)) else c("--pfile", pg)
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("plink2_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv"))
        argv <- c(geno, "--keep", cmp_keep_file(ds, keep, paste0(pre, ".keep")), "--pheno", f, "--pheno-name", "y", if (type == "binary") "--1",
                  if (length(cov)) c("--covar", f, "--covar-name", paste(cov, collapse = ","), "--covar-variance-standardize"),
                  "--glm", "omit-ref", "hide-covar", "firth-fallback", if (!length(cov)) "allow-no-covars",
                  "cols=chrom,pos,ref,alt,a1count,a1freq,firth,test,nobs,beta,se,tz,p,err",
                  "--threads", as.integer(args$threads %||% 1L), "--memory", as.integer(cmp_num(args$memory_mb, 2000)), "--out", pre)
        cmp_exec(plink2, argv, paste0(pre, ".stdout"), "plink2 --glm")
        out <- Sys.glob(paste0(pre, ".y.glm.*")); out <- out[!grepl("\\.id$", out)]
        if (length(out) != 1L) ss_stop("plink2 --glm wrote ", length(out), " result tables for ", s)
        r <- cmp_parse_plink2_glm(out)
        r[, rule_other := cmp_kv(input = if (is.null(pg)) "hardcall" else "dosage", covars_dropped = length(attr(d, "dropped")))]
        r[, p_base := p]; r
    })
}
