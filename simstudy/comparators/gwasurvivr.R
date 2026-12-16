# simstudy/comparators/gwasurvivr.R: gwasurvivr, a Cox model per variant for unrelated people (cmp.gwasurvivr.strat / .mega)
# ============================================================================
# Time to event only; a Wald test from a full Cox fit per variant; relatives are NOT modelled (a planted-fault
# comparator in cells with families). Bioconductor package gwasurvivr, called in-process:
#   gwasurvivr::plinkCoxSurv(bed.file, covariate.file, id.column, sample.ids, time.to.event, event, covariates,
#                            inter.term = NULL, print.covs = "only", out.file, chunk.size, maf.filter = NULL,
#                            flip.dosage = FALSE, verbose = FALSE, clusterObj = NULL)
#   (argument names and meanings: R/plinkCoxSurv.R of suchestoncampbelllab/gwasurvivr: "bed.file character of name of
#    plink files", "covariate.file data.frame comprising phenotype information", "flip.dosage = FALSE: the effect allele
#    is A1 (allele coded 1 ...)"; out.file: "<out.file>.coxph" is written.)
# Status: NOT executed here (gwasurvivr is not installed). UNVERIFIED: whether bed.file takes the prefix or the .bed
# name in the installed version (the wrapper gives the .bed name, as the package vignette does), and the exact header
# of <out.file>.coxph; the parser accepts the vignette's names (RSID A0 A1 PVALUE COEF SE.COEF Z N N.EVENT) and says
# which column is missing otherwise.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("gwasurvivr", function() { p <- cmp_pkg_probe("gwasurvivr", "gwasurvivr"); if (p$status == "installed") p$detail <- "plinkCoxSurv=yes"; p })

# cmp_parse_gwasurvivr(file, effect = "A1"): <out>.coxph -> the standard columns. effect = which allele column holds
# the effect allele (A1 with flip.dosage = FALSE).
cmp_parse_gwasurvivr <- function(file, effect = "A1") {
    d <- data.table::fread(file, header = TRUE, na.strings = c("NA", "NaN"))
    miss <- setdiff(c("RSID", effect, "PVALUE", "COEF", "SE.COEF"), names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(miss, collapse = ", "), " (not a gwasurvivr .coxph table?)")
    ne <- intersect(c("N.EVENT", "NEVENT", "N_EVENT"), names(d))[1]; maf <- intersect(c("SAMP_MAF", "exp_freq_A1"), names(d))[1]
    n <- if ("N" %in% names(d)) as.integer(d$N) else NA_integer_
    data.table::data.table(variant_id = as.character(d$RSID), beta = cmp_orient(as.numeric(d$COEF), as.character(d[[effect]])), se = as.numeric(d$SE.COEF),
        stat = as.numeric(d$COEF) / as.numeric(d$SE.COEF) * ifelse(d[[effect]] == "A", 1, -1), df = 1, p = as.numeric(d$PVALUE), n = n,
        mac = if (!is.na(maf)) 2 * n * pmin(d[[maf]], 1 - d[[maf]]) else NA_real_)
}

ss_cmp_gwasurvivr <- function(ds, trait, mode, args) {
    no <- cmp_require("gwasurvivr"); if (!is.null(no)) return(no)
    if (SS_TRAITS[[trait]] != "tte") return(ss_status("not_applicable", "gwasurvivr is a time-to-event method"))
    bfile <- cmp_plink(ds, args)
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        # gwasurvivr converts the .bed to GDS next to its input: give it its own links so that strata do not collide
        pre <- file.path(args$tmpdir, paste0("gwasurvivr_", s))
        for (e in c(".bed", ".bim", ".fam")) if (!file.symlink(paste0(bfile, e), paste0(pre, e))) file.copy(paste0(bfile, e), paste0(pre, e))
        utils::capture.output(gwasurvivr::plinkCoxSurv(bed.file = paste0(pre, ".bed"), covariate.file = as.data.frame(d), id.column = "IID", sample.ids = d$IID, time.to.event = "time", event = "event",
            covariates = cov, inter.term = NULL, print.covs = "only", out.file = pre, chunk.size = 5000, maf.filter = NULL, flip.dosage = FALSE, verbose = FALSE, clusterObj = NULL),
            file = paste0(pre, ".stdout"))
        r <- cmp_parse_gwasurvivr(cmp_need_file(paste0(pre, ".coxph"), "gwasurvivr"))
        r[, `:=`(p_base = p, rule_other = cmp_kv(input = "hardcall", relatives = "ignored", test = "wald"))]
        r
    })
}
