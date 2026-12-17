# simstudy/comparators/regenie.R: REGENIE two-step whole-genome regression (cmp.regenie.strat / .mega)
# ============================================================================
# Step 1 (ridge predictions, leave one chromosome out) on the dataset's background markers, step 2 on the tested
# variants. Quantitative (--qt), binary (--bt, Firth by rule) and, when the installed program has it, time to event
# (--t2e). The time-to-event support is DETECTED from the program's own --help (the option --t2e), never assumed from
# a version number: a REGENIE without it returns not_applicable for tte.
# Options: from `regenie --help` of the program itself (v4.1 read here) and the REGENIE documentation
# (rgcgithub.github.io/regenie/options/), as marked:
#   step 1  --step 1 --bed <prefix> --keep <file> --phenoFile --phenoColList --covarFile --covarColList --bsize 100
#           --qt | --bt | --t2e --eventColList <event column>      (--help: "--t2e analyze phenotypes as time to event",
#           "--eventColList comma separated list of event names")
#           --lowmem --lowmem-prefix <tmp> --out <prefix> --threads <n>
#   step 2  --step 2 --bed | --pgen <prefix> --pred <prefix>_pred.list --bsize 400 --minMAC <mac_min>
#           binary: --firth --approx --pThresh <firth_p> ("--firth use Firth correction for p-values less than
#           threshold", "--approx use approximation to Firth correction", "--pThresh P-value threshold below which to
#           apply Firth/SPA correction [default is 0.05]"); time to event: --firth --approx as well
#           --apply-rint when args$rint (rank-inverse-normal transform of a quantitative trait)
# The effect allele: with PLINK .bed input REGENIE takes the LAST allele of the .bim as reference unless --ref-first is
# given ("--ref-first use the first allele as the reference for BGEN or PLINK bed/bim/fam input [default assumes the
# last allele is the reference]"), so ALLELE1 = .bim column 5 = ALT. The parser checks ALLELE1 anyway.
# Arguments (args): bsize1 (100), bsize2 (400), mac_min (10), firth_p (0.05), rint (FALSE), dosage (FALSE),
#   step1_mac_min (5): step 1 uses only the background markers with at least this many minor-allele copies in the
#   stratum (REGENIE stops on a monomorphic one); rule_other step1_markers / step1_dropped_low_mac say how many.
# Status: executed for real in tests/cmp/test_real_tools.R with regenie v4.1 (quant, mrd, binary, tte).
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("regenie", function() {
    p <- ss_find_tool("regenie"); if (is.na(p)) return(cmp_probe_result("regenie", detail = "regenie is not on PATH (or SS_TOOL_REGENIE)"))
    v <- cmp_capture(p, "--version"); h <- cmp_capture(p, "--help")
    cmp_probe_result("regenie", p, sub("^v", "", trimws(v[length(v)])), detail = paste0("t2e=", if (any(grepl("--t2e", h, fixed = TRUE))) "yes" else "no"))
})

# cmp_parse_regenie(file): a step 2 table <out>_<pheno>.regenie (space-separated: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ
# [INFO] N TEST BETA SE CHISQ LOG10P EXTRA) -> the standard columns. TEST == ADD rows only. EXTRA "FIRTH" / "SPA" set
# rule_firth / rule_spa; "TEST_FAIL" gives a failed row.
cmp_parse_regenie <- function(file, binary = FALSE) {
    d <- data.table::fread(file, sep = " ", header = TRUE, na.strings = c("NA", "nan"), colClasses = list(character = c("ID", "ALLELE0", "ALLELE1")), fill = TRUE)
    miss <- setdiff(c("ID", "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P"), names(d))
    if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not a REGENIE step 2 table?)")
    d <- d[TEST == "ADD"]
    extra <- if ("EXTRA" %in% names(d)) as.character(d$EXTRA) else rep(NA_character_, nrow(d)); extra[is.na(extra)] <- ""
    p <- 10^(-as.numeric(d$LOG10P)); fail <- grepl("TEST_FAIL", extra, fixed = TRUE) | is.na(p)
    data.table::data.table(variant_id = d$ID, beta = cmp_orient(as.numeric(d$BETA), d$ALLELE1), se = as.numeric(d$SE), stat = as.numeric(d$CHISQ), df = 1,
        p = ifelse(fail, NA_real_, p), n = as.integer(d$N), mac = 2 * d$N * pmin(d$A1FREQ, 1 - d$A1FREQ),
        rule_firth = if (binary) as.integer(grepl("FIRTH", extra, fixed = TRUE)) else NA_integer_,
        rule_spa = if (binary) as.integer(grepl("SPA", extra, fixed = TRUE)) else NA_integer_,
        status = ifelse(fail, "failed:regenie_test_fail", "ok"))
}

ss_cmp_regenie <- function(ds, trait, mode, args) {
    no <- cmp_require("regenie"); if (!is.null(no)) return(no)
    pr <- ss_cmp_probe("regenie"); type <- SS_TRAITS[[trait]]
    if (type == "tte" && !grepl("t2e=yes", pr$detail, fixed = TRUE)) return(ss_status("not_applicable", paste0("regenie ", pr$version, " has no --t2e (time to event needs REGENIE 4.0 or later)")))
    if (!length(ds$idx$bg)) return(ss_status("not_applicable", "the dataset has no background variants for step 1"))
    regenie <- ss_find_tool("regenie"); thr <- as.integer(args$threads %||% 1L)
    step1 <- cmp_plink(ds, args, "bg")
    pg <- if (cmp_flag(args$dosage)) cmp_pgen_dosage(ds, args) else NULL
    geno2 <- if (is.null(pg)) c("--bed", cmp_plink(ds, args)) else c("--pgen", pg)
    tflag <- switch(type, quantitative = "--qt", binary = "--bt", tte = "--t2e")
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("regenie_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.txt"), sep = " ")
        kf <- cmp_keep_file(ds, keep, paste0(pre, ".keep"))
        ycol <- if (type == "tte") "time" else "y"
        common <- c("--keep", kf, "--phenoFile", f, "--phenoColList", ycol, if (type == "tte") c("--eventColList", "event"),
                    if (length(cov)) c("--covarFile", f, "--covarColList", paste(cov, collapse = ",")), tflag, if (cmp_flag(args$rint) && type == "quantitative") "--apply-rint",
                    "--threads", thr)
        # step 1 stops ("SNP ... has low variance") on a background marker that is monomorphic in the stratum: give it only
        # the markers with at least step1_mac_min minor-allele copies among the stratum's people
        mb <- cmp_mac(ds, ds$idx$bg, keep)$mac; use <- mb >= cmp_num(args$step1_mac_min, 5)
        if (sum(use) < 2) return(ss_status("not_applicable", sprintf("regenie step 1: %d of %d background markers have >= %g minor-allele copies in the stratum", sum(use), length(mb), cmp_num(args$step1_mac_min, 5))))
        ext <- cmp_write_table(data.table::data.table(id = ds$variants$variant_id[ds$idx$bg[use]]), paste0(pre, ".step1.extract"), header = FALSE)
        cmp_exec(regenie, c("--step", 1, "--bed", step1, "--extract", ext, common, "--bsize", as.integer(cmp_num(args$bsize1, 100)), "--lowmem", "--lowmem-prefix", paste0(pre, "_tmp"), "--out", paste0(pre, "_s1")),
                 paste0(pre, ".step1.stdout"), "regenie step 1")
        pred <- paste0(pre, "_s1_pred.list")
        if (!file.exists(pred) || file.size(pred) == 0) { lg <- if (file.exists(paste0(pre, "_s1.log"))) readLines(paste0(pre, "_s1.log"), warn = FALSE) else character(0)
            why <- grep("converge|WARNING|ERROR", lg, value = TRUE, ignore.case = TRUE); ss_stop("regenie step 1 gave no prediction for the trait", if (length(why)) paste0(" (", trimws(why[1]), ")") else " (empty _pred.list)") }
        cmp_exec(regenie, c("--step", 2, geno2, common, "--pred", pred, "--bsize", as.integer(cmp_num(args$bsize2, 400)), "--minMAC", cmp_num(args$mac_min, 10),
                            if (type != "quantitative") c("--firth", "--approx", "--pThresh", cmp_num(args$firth_p, 0.05)), "--out", paste0(pre, "_s2")),
                 paste0(pre, ".step2.stdout"), "regenie step 2")
        r <- cmp_parse_regenie(cmp_need_file(paste0(pre, "_s2_", ycol, ".regenie"), "regenie step 2"), binary = type != "quantitative")
        r[, rule_other := cmp_kv(input = if (is.null(pg)) "hardcall" else "dosage", version = pr$version, step1_markers = sum(use), step1_dropped_low_mac = sum(!use))]
        r
    })
}
