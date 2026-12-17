# simstudy/comparators/bolt.R: BOLT-LMM (cmp.bolt.strat / .mega)
# ============================================================================
# quant and mrd only (a linear mixed model). The model SNPs are the dataset's background markers, the tested variants
# are the null + causal ones; both are in one PLINK fileset (all variant sets), as BOLT-LMM wants.
#   bolt --bfile=<prefix> --phenoFile=<FID IID y ...> --phenoCol=y --covarFile=<same file> --qCovarCol=<name> (one per
#        covariate) --modelSnps=<file of background variant ids> --lmm --LDscoresUseChip --statsFile=<out>
#        --numThreads=<n>
#   (BOLT-LMM v2.4 / v2.5 manual, sections "Reference genotypes / model SNPs" (--modelSnps), "Phenotypes" (--phenoFile
#    --phenoCol), "Covariates" (--covarFile --qCovarCol), "Association" (--lmm), "Reference LD scores"
#    (--LDscoresUseChip: use the genotypes' own LD scores), "Output" (--statsFile: SNP CHR BP GENPOS ALLELE1 ALLELE0
#    A1FREQ F_MISS BETA SE P_BOLT_LMM_INF [P_BOLT_LMM]).) People without a phenotype row are left out by BOLT itself.
# ALLELE1 = the first allele of the .bim = ALT: the effect allele.
# Status: NOT executed here (BOLT-LMM is not installed: the conda package needs more disk than this machine had).
# unverified_flags: the options above are from the manual as remembered, not checked against the program; BOLT-LMM also
# warns below 5,000 people and may refuse very small strata.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("bolt", function() {
    p <- ss_find_tool("bolt"); if (is.na(p)) return(cmp_probe_result("bolt", detail = "bolt is not on PATH (or SS_TOOL_BOLT)"))
    h <- cmp_capture(p, "--help"); v <- grep("BOLT-LMM, v", h, value = TRUE)[1]
    cmp_probe_result("bolt", p, if (is.na(v)) NA_character_ else sub("^.*BOLT-LMM, v([^ ]+).*$", "\\1", v), detail = paste0("LDscoresUseChip=", if (any(grepl("LDscoresUseChip", h, fixed = TRUE))) "yes" else "unknown"))
})

# cmp_parse_bolt(file): a --statsFile table -> the standard columns. p = P_BOLT_LMM when present (the non-infinitesimal
# model), else P_BOLT_LMM_INF; p_base = P_BOLT_LMM_INF.
cmp_parse_bolt <- function(file) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "nan", "-nan"), colClasses = list(character = c("SNP", "ALLELE1", "ALLELE0")))
    miss <- setdiff(c("SNP", "ALLELE1", "A1FREQ", "BETA", "SE", "P_BOLT_LMM_INF"), names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not a BOLT-LMM stats file?)")
    data.table::data.table(variant_id = d$SNP, beta = cmp_orient(as.numeric(d$BETA), d$ALLELE1), se = as.numeric(d$SE), stat = as.numeric(d$BETA) / as.numeric(d$SE) * ifelse(d$ALLELE1 == "A", 1, -1), df = 1,
        p = as.numeric(if ("P_BOLT_LMM" %in% names(d)) d$P_BOLT_LMM else d$P_BOLT_LMM_INF), p_base = as.numeric(d$P_BOLT_LMM_INF), af = as.numeric(d$A1FREQ))
}
ss_cmp_bolt <- function(ds, trait, mode, args) {
    no <- cmp_require("bolt"); if (!is.null(no)) return(no)
    if (SS_TRAITS[[trait]] != "quantitative") return(ss_status("not_applicable", "BOLT-LMM is a linear mixed model: quantitative traits only"))
    if (!length(ds$idx$bg)) return(ss_status("not_applicable", "the dataset has no background variants for the model SNPs"))
    bolt <- ss_find_tool("bolt"); bfile <- cmp_plink(ds, args, "all"); tested <- ds$variants$variant_id[cmp_test_idx(ds, args)]
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("bolt_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.txt"), sep = " ")
        ms <- paste0(pre, ".modelSnps"); writeLines(ds$variants$variant_id[ds$idx$bg], ms)
        cmp_exec(bolt, c(paste0("--bfile=", bfile), paste0("--phenoFile=", f), "--phenoCol=y", if (length(cov)) c(paste0("--covarFile=", f), paste0("--qCovarCol=", cov)),
                         paste0("--modelSnps=", ms), "--lmm", "--LDscoresUseChip", paste0("--statsFile=", pre, ".stats"), paste0("--numThreads=", as.integer(args$threads %||% 1L))),
                 paste0(pre, ".stdout"), "bolt --lmm")
        r <- cmp_parse_bolt(cmp_need_file(paste0(pre, ".stats"), "bolt"))[variant_id %in% tested]
        r[, `:=`(n = length(keep), mac = 2 * length(keep) * pmin(af, 1 - af), rule_other = cmp_kv(model_snps = length(ds$idx$bg), input = "hardcall"))]
        r[, af := NULL]; r
    })
}
