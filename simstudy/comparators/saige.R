# simstudy/comparators/saige.R: SAIGE two-step mixed model with saddlepoint (cmp.saige.strat / .mega)
# ============================================================================
# quant, mrd (--traitType=quantitative) and binary (--traitType=binary). Step 1 fits the null mixed model on the
# dataset's background markers (the full GRM is SAIGE's own, from those markers); with args$sparse_grm = TRUE it uses
# the dataset's pedigree GRM instead (--useSparseGRMtoFitNULL). Step 2 tests the PLINK file of tested variants.
# The programs are SAIGE's wrapper scripts step1_fitNULLGLMM.R and step2_SPAtests.R (on PATH, or SS_TOOL_STEP1_FITNULLGLMM_R
# / SS_TOOL_STEP2_SPATESTS_R). NOTE: FELIX and GATE ship scripts with the SAME names; keep SAIGE's first on PATH for this
# wrapper, or set the two variables (comparators/README.md).
# Options: every one is a make_option() of SAIGE's extdata/step1_fitNULLGLMM.R / step2_SPAtests.R (read from the SAIGE
# repository, saigegit/SAIGE main, and from the FELIX fork's copies in extdata/):
#   step 1  --plinkFile --phenoFile --phenoCol --covarColList --sampleIDColinphenoFile=IID --traitType --invNormalize
#           --outputPrefix --nThreads --LOCO=FALSE --IsOverwriteVarianceRatioFile=TRUE
#           [--useSparseGRMtoFitNULL=TRUE --sparseGRMFile --sparseGRMSampleIDFile]
#   step 2  --bedFile --bimFile --famFile --AlleleOrder=alt-first (.bim column 5 = ALT) --GMMATmodelFile=<prefix>.rda
#           --varianceRatioFile=<prefix>.varianceRatio.txt --SAIGEOutputFile --minMAF=0 --minMAC --LOCO=FALSE
#           --SPAcutoff --is_output_moreDetails=TRUE; binary: --is_Firth_beta=TRUE --pCutoffforFirth
#           [--sparseGRMFile --sparseGRMSampleIDFile]
# LOCO is off: the tested variants are simulated unlinked to the background markers.
# Arguments (args): mac_min (10), spa_cutoff (2), firth_p (0.05), rint (FALSE), sparse_grm (FALSE).
# Status: NOT executed here (SAIGE is not installed on this machine); the parser is unit-tested on canned output.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("saige", function() {
    s1 <- ss_find_tool("step1_fitNULLGLMM.R"); s2 <- ss_find_tool("step2_SPAtests.R")
    if (is.na(s1) || is.na(s2)) return(cmp_probe_result("saige", detail = "step1_fitNULLGLMM.R / step2_SPAtests.R are not on PATH (or SS_TOOL_STEP1_FITNULLGLMM_R, SS_TOOL_STEP2_SPATESTS_R)"))
    h <- cmp_capture(s2, "--help")
    if (!any(grepl("--bedFile", h, fixed = TRUE))) return(cmp_probe_result("saige", s1, detail = "step2_SPAtests.R has no --bedFile option (SAIGE >= 1.0 is needed), or it does not start", installed = FALSE))
    fork <- if (any(grepl("--FELIXlaPrefix", h, fixed = TRUE))) "felix_fork" else "saige"
    h1 <- cmp_capture(s1, "--help")
    cmp_probe_result("saige", s1, NA_character_, detail = paste0("scripts=", fork, ";survival=", if (any(grepl("--eventTimeCol", h1, fixed = TRUE))) "yes" else "no"))
})

# cmp_parse_saige(file): a SAIGE single-variant table (SAIGE >= 1.0: CHR POS MarkerID Allele1 Allele2 AC_Allele2
# AF_Allele2 MissingRate BETA SE Tstat var p.value [p.value.NA Is.SPA ...] N | N_case N_ctrl; older SAIGE / GATE: SNPID,
# Is.SPA.converge, N) -> the standard columns. The effect allele is Allele2.
cmp_parse_saige <- function(file) {
    d <- data.table::fread(file, header = TRUE, na.strings = c("NA", "nan", "NaN"))
    idc <- intersect(c("MarkerID", "SNPID"), names(d))[1]
    miss <- setdiff(c("Allele2", "BETA", "SE", "p.value"), names(d)); if (is.na(idc) || length(miss)) ss_stop(basename(file), " is not a SAIGE result table (lacks ", paste(c(if (is.na(idc)) "MarkerID", miss), collapse = ", "), ")")
    n <- if ("N" %in% names(d)) d$N else if (all(c("N_case", "N_ctrl") %in% names(d))) d$N_case + d$N_ctrl else NA_integer_
    ac <- if ("AC_Allele2" %in% names(d)) as.numeric(d$AC_Allele2) else NA_real_
    spa <- intersect(c("Is.SPA", "Is.SPA.converge"), names(d))[1]
    ace <- if (all(c("AF_case", "N_case") %in% names(d))) 2 * d$N_case * pmin(d$AF_case, 1 - d$AF_case) else NA_real_
    data.table::data.table(variant_id = as.character(d[[idc]]), beta = cmp_orient(as.numeric(d$BETA), as.character(d$Allele2)), se = as.numeric(d$SE),
        stat = if ("Tstat" %in% names(d)) as.numeric(d$Tstat) * ifelse(d$Allele2 == "A", 1, -1) else NA_real_, df = 1, p = as.numeric(d$p.value),
        p_base = if ("p.value.NA" %in% names(d)) as.numeric(d$p.value.NA) else NA_real_, n = as.integer(n), mac = pmin(ac, 2 * n - ac), mac_events = ace,
        rule_spa = if (!is.na(spa)) as.integer(as.logical(d[[spa]])) else NA_integer_)
}

ss_cmp_saige <- function(ds, trait, mode, args) {
    no <- cmp_require("saige"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "SAIGE's time-to-event model is GATE (cmp.gate.*)"))
    if (!length(ds$idx$bg)) return(ss_status("not_applicable", "the dataset has no background variants for step 1"))
    s1 <- ss_find_tool("step1_fitNULLGLMM.R"); s2 <- ss_find_tool("step2_SPAtests.R")
    bg <- cmp_plink(ds, args, "bg"); tst <- cmp_plink(ds, args); sparse <- cmp_flag(args$sparse_grm); grm <- if (sparse) cmp_grm_saige(ds, args)
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("saige_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv"))
        cmp_exec(s1, c(paste0("--plinkFile=", bg), paste0("--phenoFile=", f), "--phenoCol=y", if (length(cov)) paste0("--covarColList=", paste(cov, collapse = ",")),
                       "--sampleIDColinphenoFile=IID", paste0("--traitType=", if (type == "binary") "binary" else "quantitative"),
                       paste0("--invNormalize=", if (cmp_flag(args$rint) && type == "quantitative") "TRUE" else "FALSE"), paste0("--outputPrefix=", pre),
                       paste0("--nThreads=", as.integer(args$threads %||% 1L)), "--LOCO=FALSE", "--IsOverwriteVarianceRatioFile=TRUE",
                       if (sparse) c("--useSparseGRMtoFitNULL=TRUE", paste0("--sparseGRMFile=", grm$mtx), paste0("--sparseGRMSampleIDFile=", grm$ids))),
                 paste0(pre, ".step1.stdout"), "SAIGE step 1")
        out <- paste0(pre, ".saige.txt")
        cmp_exec(s2, c(paste0("--bedFile=", tst, ".bed"), paste0("--bimFile=", tst, ".bim"), paste0("--famFile=", tst, ".fam"), "--AlleleOrder=alt-first",
                       paste0("--GMMATmodelFile=", cmp_need_file(paste0(pre, ".rda"), "SAIGE step 1")), paste0("--varianceRatioFile=", cmp_need_file(paste0(pre, ".varianceRatio.txt"), "SAIGE step 1")),
                       paste0("--SAIGEOutputFile=", out), "--minMAF=0", paste0("--minMAC=", cmp_num(args$mac_min, 10)), "--LOCO=FALSE", paste0("--SPAcutoff=", cmp_num(args$spa_cutoff, 2)),
                       "--is_output_moreDetails=TRUE", if (type == "binary") c("--is_Firth_beta=TRUE", paste0("--pCutoffforFirth=", cmp_num(args$firth_p, 0.05))),
                       if (sparse) c(paste0("--sparseGRMFile=", grm$mtx), paste0("--sparseGRMSampleIDFile=", grm$ids))),
                 paste0(pre, ".step2.stdout"), "SAIGE step 2")
        r <- cmp_parse_saige(cmp_need_file(out, "SAIGE step 2"))
        r[, rule_other := cmp_kv(grm = if (sparse) "sparse_pedigree" else "full_from_bg", step1_markers = length(ds$idx$bg), input = "hardcall")]
        r
    })
}
