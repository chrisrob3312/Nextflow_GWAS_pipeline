# simstudy/comparators/gate.R: GATE, the frailty-model time-to-event test of the SAIGE family (cmp.gate.strat / .mega)
# ============================================================================
# Time to event only. The R package GATE (weizhou0/GATE; "changed the package name to GATE from SAIGE" at 0.44.1) is
# called in-process through the two functions its step scripts call, with the scripts' own argument names
# (extdata/step1_fitNULLGLMM.R -> fitNULLGLMM(), extdata/step2_SPAtests.R -> SPAGMMATtest()):
#   fitNULLGLMM(plinkFile, phenoFile, phenoCol = "event", eventTimeCol = "time", traitType = "survival", covarColList,
#               sampleIDColinphenoFile = "IID", invNormalize = FALSE, nThreads, LOCO = FALSE, outputPrefix,
#               [IsSparseKin = TRUE, useSparseGRMtoFitNULL = TRUE, sparseGRMFile, sparseGRMSampleIDFile])
#       GATE README: "for step1, two additional arguments are used: eventTimeCol, eventTimeBinSize ... traitType =
#       'survival' ... phenoCol is for event status (0 or 1 is for censored or event)".
#   SPAGMMATtest(vcfFile, vcfFileIndex, vcfField = "GT", chrom, sampleFile, GMMATmodelFile, varianceRatioFile,
#                SAIGEOutputFile, minMAF = 0, minMAC, IsOutputAFinCaseCtrl = TRUE, IsOutputNinCaseCtrl = TRUE)
#       GATE's step 2 reads VCF / BGEN / SAV, not PLINK: the tested variants go in as a bgzipped, tabix-indexed VCF, one
#       call per chromosome (--chrom is required with a VCF).
# eventTimeBinSize is left NULL (raw event times), as the README allows.
# Arguments (args): mac_min (10), sparse_grm (FALSE).
# Status: NOT executed here (GATE is not installed); flags are from the scripts' source, the result parser is
# cmp_parse_saige() (unit-tested on canned output). UNVERIFIED: the exact result columns of GATE 0.45 for survival.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
if (!exists("cmp_parse_saige", mode = "function")) sys.source(file.path(SS_ROOT, "comparators", "saige.R"), envir = globalenv())

cmp_register_probe("gate", function() {
    p <- cmp_pkg_probe("gate", "GATE"); if (p$status != "installed") return(p)
    miss <- c(if (is.na(ss_find_tool("bgzip"))) "bgzip", if (is.na(ss_find_tool("tabix"))) "tabix")
    if (length(miss)) return(cmp_probe_result("gate", p$path, p$version, paste0("GATE is installed but ", paste(miss, collapse = " and "), " (for its VCF input) is not on PATH"), installed = FALSE))
    ok <- all(c("fitNULLGLMM", "SPAGMMATtest") %in% getNamespaceExports("GATE"))
    cmp_probe_result("gate", p$path, p$version, detail = if (ok) "fitNULLGLMM=yes;SPAGMMATtest=yes" else "the package GATE lacks fitNULLGLMM / SPAGMMATtest", installed = ok)
})

ss_cmp_gate <- function(ds, trait, mode, args) {
    no <- cmp_require("gate"); if (!is.null(no)) return(no)
    if (SS_TRAITS[[trait]] != "tte") return(ss_status("not_applicable", "GATE is a time-to-event method"))
    if (!length(ds$idx$bg)) return(ss_status("not_applicable", "the dataset has no background variants for step 1"))
    bg <- cmp_plink(ds, args, "bg"); vcf <- cmp_vcf_phased(ds, args); idx <- cmp_test_idx(ds, args)
    if (!vcf$bgz) return(ss_status("not_installed", "bgzip / tabix are needed for GATE's VCF input"))
    sparse <- cmp_flag(args$sparse_grm); grm <- if (sparse) cmp_grm_saige(ds, args)
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("gate_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv"))
        a1 <- list(plinkFile = bg, phenoFile = f, phenoCol = "event", eventTimeCol = "time", traitType = "survival", invNormalize = FALSE, covarColList = cov,
                   sampleIDColinphenoFile = "IID", nThreads = as.integer(args$threads %||% 1L), LOCO = FALSE, outputPrefix = pre)
        if (sparse) a1 <- c(a1, list(IsSparseKin = TRUE, useSparseGRMtoFitNULL = TRUE, sparseGRMFile = grm$mtx, sparseGRMSampleIDFile = grm$ids))
        utils::capture.output(do.call(GATE::fitNULLGLMM, a1), file = paste0(pre, ".step1.stdout"))
        sf <- paste0(pre, ".samples"); writeLines(ds$samples$iid, sf)
        res <- lapply(sort(unique(ds$variants$chr[idx])), function(ch) {
            out <- paste0(pre, ".chr", ch, ".txt")
            utils::capture.output(GATE::SPAGMMATtest(vcfFile = vcf$file, vcfFileIndex = paste0(vcf$file, ".tbi"), vcfField = "GT", chrom = as.character(ch), sampleFile = sf,
                GMMATmodelFile = cmp_need_file(paste0(pre, ".rda"), "GATE step 1"), varianceRatioFile = cmp_need_file(paste0(pre, ".varianceRatio.txt"), "GATE step 1"),
                SAIGEOutputFile = out, minMAF = 0, minMAC = cmp_num(args$mac_min, 10), IsOutputAFinCaseCtrl = TRUE, IsOutputNinCaseCtrl = TRUE), file = paste0(pre, ".step2.stdout"), append = TRUE)
            if (file.exists(out) && file.size(out) > 0) cmp_parse_saige(out) else NULL })
        r <- data.table::rbindlist(res, fill = TRUE)
        if (nrow(r)) r[, rule_other := cmp_kv(grm = if (sparse) "sparse_pedigree" else "full_from_bg", version = ss_cmp_probe("gate")$version, input = "hardcall")]
        r
    })
}
