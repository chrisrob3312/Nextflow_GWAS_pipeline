# simstudy/comparators/fastgwa.R: GCTA fastGWA (quant, mrd) and fastGWA-GLMM (binary) with a sparse GRM
# (cmp.fastgwa.strat / .mega)
# ============================================================================
# The sparse GRM is the dataset's pedigree GRM (kinship.tsv x 2), written once in GCTA's sparse format.
#   quant, mrd  --fastGWA-mlm. Among people with no related pair GCTA v1.94.1 stops ("the Hi matrix is not
#               invertible": seen here), so the wrapper then runs the same program's linear regression
#               (--fastGWA-lr) and says so in rule_other (model=lr). With relatives but a genetic variance that is
#               not significant, GCTA itself switches to linear regression (its log says so). When it keeps the
#               genetic variance it tunes on 2,000 variants; in a smaller dataset that stop is not_applicable.
#   binary      --fastGWA-mlm-binary (fastGWA-GLMM), always with the sparse GRM. It tunes its saddlepoint on 2,000
#               variants of the genotype file ("can't read 2000 SNPs" otherwise: seen here), so the genotype file is
#               the whole dataset (all variant sets) and the result is cut back to the tested variants; a dataset
#               with fewer than 2,000 variants is not_applicable.
# Options (GCTA manual, "fastGWA" / "fastGWA-GLMM", yanglab.westlake.edu.cn/software/gcta/#fastGWA; each is listed in
# the program's own option summary of v1.94.1):
#   --bfile <prefix> --grm-sparse <prefix> --fastGWA-mlm | --fastGWA-mlm-binary | --fastGWA-lr
#   --pheno <FID IID y, no header> --qcovar <FID IID covariates, no header> --keep <FID IID>
#   --maf 0 (the manual's filter default is 0.0001) --thread-num <n> --out <prefix>
#   --joint-covar for fastGWA-GLMM (the manual's fastGWA-GLMM example; the option is in the v1.94.1 program)
# Output <out>.fastGWA: CHR SNP POS A1 A2 N AF1 BETA SE P (binary: T SE_T P_noSPA BETA SE P CONVERGE); A1 = the effect
# allele = .bim column 5 = ALT.
# Status: executed for real in tests/cmp/test_real_tools.R with gcta64 v1.94.1.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("fastgwa", function() {
    p <- ss_find_tool("gcta64"); if (is.na(p)) return(cmp_probe_result("fastgwa", detail = "gcta64 is not on PATH (or SS_TOOL_GCTA64)"))
    v <- cmp_capture(p); v <- grep("version", v, value = TRUE)[1]
    cmp_probe_result("fastgwa", p, sub("^.*version v?([^ ]+).*$", "\\1", v), detail = "fastGWA=yes")
})

# cmp_parse_fastgwa(file): <out>.fastGWA -> the standard columns. Binary tables (fastGWA-GLMM) carry P_noSPA: p_base,
# and rule_spa = 1 where the saddlepoint changed the p.
cmp_parse_fastgwa <- function(file) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "nan", "-nan", "inf"), colClasses = list(character = c("SNP", "A1", "A2")))
    miss <- setdiff(c("SNP", "A1", "N", "AF1", "BETA", "SE", "P"), names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not a fastGWA table?)")
    glmm <- "P_noSPA" %in% names(d)
    data.table::data.table(variant_id = d$SNP, beta = cmp_orient(as.numeric(d$BETA), d$A1), se = as.numeric(d$SE), stat = as.numeric(d$BETA) / as.numeric(d$SE) * ifelse(d$A1 == "A", 1, -1), df = 1,
        p = as.numeric(d$P), p_base = if (glmm) as.numeric(d$P_noSPA) else as.numeric(d$P), n = as.integer(d$N), mac = 2 * d$N * pmin(d$AF1, 1 - d$AF1),
        rule_spa = if (glmm) as.integer(!is.na(d$P) & !is.na(d$P_noSPA) & abs(d$P - d$P_noSPA) > 1e-12 * pmax(d$P, d$P_noSPA)) else NA_integer_)
}

ss_cmp_fastgwa <- function(ds, trait, mode, args) {
    no <- cmp_require("fastgwa"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "fastGWA has no time-to-event model"))
    if (type == "binary" && ds$m < 2000L) return(ss_status("not_applicable", "fastGWA-GLMM tunes on 2,000 variants of the genotype file; the dataset has fewer"))
    gcta <- ss_find_tool("gcta64"); bfile <- cmp_plink(ds, args, "all"); grm <- cmp_grm_gcta(ds, args)
    tested <- ds$variants$variant_id[cmp_test_idx(ds, args)]
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("fastgwa_", s))
        fp <- cmp_write_table(d[, .(FID, IID, y)], paste0(pre, ".pheno"), header = FALSE)
        fq <- if (length(cov)) cmp_write_table(d[, c("FID", "IID", cov), with = FALSE], paste0(pre, ".qcovar"), header = FALSE)
        rel <- cmp_has_relatives(ds, keep)
        model <- if (type == "binary") "--fastGWA-mlm-binary" else if (!rel) "--fastGWA-lr" else "--fastGWA-mlm"
        argv <- c("--bfile", bfile, if (model != "--fastGWA-lr") c("--grm-sparse", grm), model, if (type == "binary") "--joint-covar",
                  "--pheno", fp, if (length(cov)) c("--qcovar", fq), "--keep", cmp_keep_file(ds, keep, paste0(pre, ".keep")), "--maf", 0,
                  "--thread-num", as.integer(args$threads %||% 1L), "--out", pre)
        # --fastGWA-mlm tunes on 2,000 variants of the genotype file when the genetic variance is kept (v1.94.1 stops
        # with "can't read 2000 SNPs", seen in the integration run); that one stop is not_applicable, any other fails
        ex <- tryCatch({ cmp_exec(gcta, argv, paste0(pre, ".stdout"), paste("gcta64", model)); NULL }, error = function(e) e)
        if (!is.null(ex)) {
            if (ds$m < 2000L && grepl("can't read 2000 SNPs", conditionMessage(ex), fixed = TRUE))
                return(ss_status("not_applicable", "fastGWA-mlm tunes on 2,000 variants of the genotype file; the dataset has fewer"))
            stop(ex)
        }
        r <- cmp_parse_fastgwa(cmp_need_file(paste0(pre, ".fastGWA"), "gcta64"))[variant_id %in% tested]
        lr <- any(grepl("will use linear regression", readLines(paste0(pre, ".stdout"), warn = FALSE), fixed = TRUE))
        r[, rule_other := cmp_kv(model = if (lr) "mlm_to_lr" else sub("^--fastGWA-", "", model), relatives = as.integer(rel), input = "hardcall")]
        r
    })
}
