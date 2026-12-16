# simstudy/comparators/felix.R: FELIX as published (cmp.felix.la)
# ============================================================================
# Mode B, everyone in one model. FELIX is a fork of SAIGE: step 1 fits SAIGE's null model, step 2 tests the ALT allele
# per local-ancestry background from a packed "FELIXla" file. quant / mrd and binary; it has NO time-to-event model
# (comparator only).
#   step 0  felixla --phase-vcf <phased.vcf.gz> --rfmix-msp <la.msp.tsv> --n-ancestries K --mac-threshold <n>
#                   --make-felixla --out <prefix>                              (tutorial/README.md, section 6 "Step 0")
#   step 1  step1_fitNULLGLMM.R --plinkFile= --phenoFile= --phenoCol=y --covarColList= --qCovarColList=
#                   --sampleIDColinphenoFile=IID --traitType=quantitative|binary --invNormalize=FALSE --outputPrefix=
#                   --nThreads= --LOCO=FALSE --IsOverwriteVarianceRatioFile=TRUE
#                   [--useSparseGRMtoFitNULL=TRUE --sparseGRMFile= --sparseGRMSampleIDFile=]   (section 7 "Step 1": "With
#                   related individuals, additionally pass --useSparseGRMtoFitNULL=TRUE and a pre-computed sparse GRM")
#   step 2  step2_SPAtests.R --FELIXlaPrefix= --chrom=<as in the VCF> --is_admixed=TRUE --number_of_ancestry=K
#                   --pvalcutoff_of_haplotype= --GMMATmodelFile=<prefix>.rda --varianceRatioFile=<prefix>.varianceRatio.txt
#                   --SAIGEOutputFile= --LOCO=FALSE --minMAF=0 --minMAC=1                      (section 8 "Step 2")
#   Output (section 9): one row per variant; per background j = 1..K BETA_c_anc<j> SE_c_anc<j> p.value_c_anc<j>
#   AC_Allele2_anc<j> N_haplo_anc<j>; P_hom_admixed_c (collapsed dose: `total`), P_het_admixed_c (`het`),
#   P_cct_admixed_c (Cauchy of the two, FELIX's headline: `primary`). "Use the _c_ columns."
# --chrom is required and step 2 has no variant filter, so the tested variants are written on ONE chromosome ("chr1",
# positions 1000, 2000, ...; cmp_chrpos) and tested in one call; FELIX tests variant by variant.
# Where the programs are looked for: felixla on PATH or SS_TOOL_FELIXLA; the two step scripts as SS_TOOL_FELIX_STEP1 /
# SS_TOOL_FELIX_STEP2, else step1_fitNULLGLMM.R / step2_SPAtests.R on PATH when that step 2 has --FELIXlaPrefix (plain
# SAIGE has the same script names). SS_FELIX_PREFIX may hold a launcher put before every command, e.g.
# "pixi run --manifest-path <felix>/pixi.toml" or "singularity exec FELIX_latest.sif".
# The registry asks for R:FELIX, but FELIX installs as the R package "SAIGE": see comparators/README.md (a marker
# package, comparators/stubs/FELIX, makes the runner's check pass where FELIX really is installed).
# Status: NOT executed here (FELIX is not built on this machine); the parser is unit-tested on the header and rows of
# FELIX's own tutorial/example_outputs/step2_results.tsv layout.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

.cmp_felix_tools <- function() {
    pre <- strsplit(trimws(Sys.getenv("SS_FELIX_PREFIX", "")), "[ \t]+")[[1]]; pre <- pre[nzchar(pre)]
    if (length(pre)) return(list(prefix = pre, felixla = "felixla", s1 = "step1_fitNULLGLMM.R", s2 = "step2_SPAtests.R"))
    s1 <- ss_find_tool("felix_step1"); s2 <- ss_find_tool("felix_step2")
    if (is.na(s1)) s1 <- ss_find_tool("step1_fitNULLGLMM.R"); if (is.na(s2)) s2 <- ss_find_tool("step2_SPAtests.R")
    list(prefix = character(0), felixla = ss_find_tool("felixla"), s1 = s1, s2 = s2)
}
.cmp_felix_exec <- function(tl, prog, argv, log, what) if (length(tl$prefix)) cmp_exec(Sys.which(tl$prefix[1])[[1]], c(tl$prefix[-1], prog, argv), log, what) else cmp_exec(prog, argv, log, what)
cmp_register_probe("felix", function() {
    tl <- .cmp_felix_tools()
    if (length(tl$prefix) && !nzchar(Sys.which(tl$prefix[1]))) return(cmp_probe_result("felix", detail = paste0("SS_FELIX_PREFIX names '", tl$prefix[1], "', which is not on PATH")))
    if (!length(tl$prefix) && (is.na(tl$felixla) || is.na(tl$s1) || is.na(tl$s2)))
        return(cmp_probe_result("felix", detail = "felixla and FELIX's step1_fitNULLGLMM.R / step2_SPAtests.R not found (SS_TOOL_FELIXLA, SS_TOOL_FELIX_STEP1, SS_TOOL_FELIX_STEP2, or SS_FELIX_PREFIX)"))
    h <- if (length(tl$prefix)) cmp_capture(Sys.which(tl$prefix[1])[[1]], c(tl$prefix[-1], tl$s2, "--help")) else cmp_capture(tl$s2, "--help")
    if (!any(grepl("FELIXlaPrefix", h, fixed = TRUE))) return(cmp_probe_result("felix", if (length(tl$prefix)) tl$prefix[1] else tl$s2, detail = "step2_SPAtests.R has no --FELIXlaPrefix option: it is SAIGE's, not FELIX's (or it does not start)", installed = FALSE))
    if (!nzchar(Sys.which("bgzip")) || !nzchar(Sys.which("tabix"))) return(cmp_probe_result("felix", tl$s2, detail = "bgzip / tabix are needed to index the phased VCF", installed = FALSE))
    cmp_probe_result("felix", if (length(tl$prefix)) Sys.which(tl$prefix[1])[[1]] else tl$felixla, NA_character_, detail = paste0("launcher=", if (length(tl$prefix)) tl$prefix[1] else "none"))
})

# cmp_parse_felix(file, K): FELIX's wide step-2 table -> long rows: anc1..ancK, total (P_hom), het (P_het), primary (P_cct)
cmp_parse_felix <- function(file, K) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "nan", "NaN", "-nan", ""))
    need <- c("MarkerID", "Allele2", "P_het_admixed_c", "P_hom_admixed_c", "P_cct_admixed_c", unlist(lapply(seq_len(K), function(j) paste0(c("BETA_c_anc", "SE_c_anc", "p.value_c_anc"), j))))
    miss <- setdiff(need, names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(head(miss, 6), collapse = ", "), " (not a FELIX step-2 table for K = ", K, "?)")
    sgn <- cmp_orient(rep(1, nrow(d)), as.character(d$Allele2)); id <- as.character(d$MarkerID)
    num <- function(nm) if (nm %in% names(d)) as.numeric(d[[nm]]) else rep(NA_real_, nrow(d))
    one <- function(tag, test) {
        b <- num(paste0("BETA_c_", tag)); s <- num(paste0("SE_c_", tag)); ac <- num(paste0("AC_Allele2_", tag)); nh <- num(paste0("N_haplo_", tag)); spa <- paste0("Is.SPA_", tag)
        data.table::data.table(variant_id = id, test = test, beta = sgn * b, se = s, stat = sgn * b / s, df = 1, p = num(paste0("p.value_c_", tag)), p_base = num(paste0("p.value.NA_", tag)),
            mac = pmin(ac, nh - ac), rule_spa = if (spa %in% names(d)) as.integer(as.logical(d[[spa]])) else NA_integer_, rule_refit = as.integer(!is.na(num(paste0("p.value_", tag))) & num(paste0("p.value_", tag)) != num(paste0("p.value_c_", tag))))
    }
    per <- data.table::rbindlist(lapply(seq_len(K), function(j) one(paste0("anc", j), paste0("anc", j))))
    tot <- one("ancALL", "total"); tot[, p := as.numeric(d$P_hom_admixed_c)]
    het <- data.table::data.table(variant_id = id, test = "het", df = K - 1, p = as.numeric(d$P_het_admixed_c))
    pri <- data.table::data.table(variant_id = id, test = "primary", p = as.numeric(d$P_cct_admixed_c), rule_other = "combo=cauchy_of_hom_and_het")
    data.table::rbindlist(list(per, tot, het, pri), fill = TRUE)
}
ss_cmp_felix <- function(ds, trait, mode, args) {
    no <- cmp_require("felix"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "FELIX has no time-to-event model"))
    if (ds$K > 32L) return(ss_status("not_applicable", "FELIX packs at most 32 backgrounds"))
    if (!length(ds$idx$bg)) return(ss_status("not_applicable", "the dataset has no background variants for step 1"))
    tl <- .cmp_felix_tools(); ph <- ss_pheno(ds, trait, args$rep); keep <- which(!is.na(ph$y)); n <- length(keep)
    # step 0, once per dataset: phased VCF + RFMix msp on one chromosome -> the packed prefix
    vcf <- cmp_vcf_phased(ds, args, onechr = TRUE); msp <- cmp_msp(ds, args, onechr = TRUE); mact <- as.integer(cmp_num(args$mac_threshold, ceiling(ds$n / 32)))
    packed <- file.path(cmp_once(cmp_cache_dir(ds, args), paste0("felixla_", .cmp_set_tag(ds, "test", args)), function(tmp)
        .cmp_felix_exec(tl, tl$felixla, c("--phase-vcf", vcf$file, "--rfmix-msp", msp, "--n-ancestries", ds$K, "--mac-threshold", mact, "--make-felixla", "--out", file.path(tmp, "packed")), file.path(tmp, "felixla.log"), "felixla")), "packed")
    d <- cmp_pheno_table(ds, ph, keep); cov <- attr(d, "covars")
    pre <- file.path(args$tmpdir, "felix"); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv")); bg <- cmp_plink(ds, args, "bg")
    rel <- cmp_has_relatives(ds, keep); grm <- if (rel) cmp_grm_saige(ds, args)
    .cmp_felix_exec(tl, tl$s1, c(paste0("--plinkFile=", bg), paste0("--phenoFile=", f), "--phenoCol=y", if (length(cov)) c(paste0("--covarColList=", paste(cov, collapse = ",")), paste0("--qCovarColList=", paste(cov, collapse = ","))),
        "--sampleIDColinphenoFile=IID", paste0("--traitType=", if (type == "binary") "binary" else "quantitative"), "--invNormalize=FALSE", paste0("--outputPrefix=", pre, "_s1"),
        paste0("--nThreads=", as.integer(args$threads %||% 1L)), "--LOCO=FALSE", "--IsOverwriteVarianceRatioFile=TRUE",
        if (rel) c("--useSparseGRMtoFitNULL=TRUE", paste0("--sparseGRMFile=", grm$mtx), paste0("--sparseGRMSampleIDFile=", grm$ids))), paste0(pre, "_s1.stdout"), "FELIX step1_fitNULLGLMM.R")
    out <- paste0(pre, "_s2.tsv"); hapcut <- cmp_num(args$haplotype_p, 5e-6)
    .cmp_felix_exec(tl, tl$s2, c(paste0("--FELIXlaPrefix=", packed), "--chrom=chr1", "--is_admixed=TRUE", paste0("--number_of_ancestry=", ds$K), paste0("--pvalcutoff_of_haplotype=", format(hapcut, scientific = FALSE)),
        paste0("--GMMATmodelFile=", pre, "_s1.rda"), paste0("--varianceRatioFile=", pre, "_s1.varianceRatio.txt"), paste0("--SAIGEOutputFile=", out), "--LOCO=FALSE", "--minMAF=0", "--minMAC=1"),
        paste0(pre, "_s2.stdout"), "FELIX step2_SPAtests.R")
    r <- cmp_parse_felix(cmp_need_file(out, "FELIX step 2"), ds$K)
    r[, `:=`(n = n, rule_other = ifelse(is.na(rule_other), "", paste0(rule_other, ";")))]
    r[, rule_other := paste0(rule_other, cmp_kv(sparse_grm = if (rel) "yes" else "no", haplotype_p = hapcut, input = "hardcall"))]
    cmp_finish(r)
}
