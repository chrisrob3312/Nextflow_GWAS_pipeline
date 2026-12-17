# simstudy/comparators/genesis.R: GENESIS mixed-model score test (cmp.genesis.strat / .mega)
# ============================================================================
# quant, mrd (gaussian) and binary (binomial; Score.SPA when args$spa, the default). The null model has the dataset's
# pedigree GRM (2 x kinship) as its covariance matrix: relatives are in the model.
#   GENESIS::fitNullModel(x = <data.frame with sample.id>, outcome = "y", covars, cov.mat = <GRM, dimnames = sample.id>,
#                         family = "gaussian" | "binomial", verbose = FALSE)          (R/fitNullModel.R, data.frame method)
#   GENESIS::assocTestSingle(<GWASTools GenotypeBlockIterator>, null.model, test = "Score" | "Score.SPA",
#                            BPPARAM = BiocParallel::SerialParam(), verbose = FALSE)   (R/assocTestSingle.R)
#   genotypes in memory: GWASTools::MatrixGenotypeReader(genotype = <variants x samples>, snpID, chromosome, position,
#                        scanID) -> GenotypeData -> GenotypeBlockIterator(snpBlock)
# The genotype matrix counts ALT ("A"), so Est is the ALT effect (one-step estimate from the score).
# Status: EXECUTED in the integration run (GENESIS 2.40.0, GWASTools 1.56.0): quant, mrd and binary, strata and mega.
# The null model is fitted on a GWASTools ScanAnnotationDataFrame (scanID = the dataset's sample index), which is what
# lets assocTestSingle() match the null model to the in-memory genotype reader.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("genesis", function() {
    p <- cmp_pkg_probe("genesis", "GENESIS"); if (p$status != "installed") return(p)
    if (!ss_has_pkg("GWASTools")) return(cmp_probe_result("genesis", p$path, p$version, "GENESIS is installed but GWASTools (its genotype iterator) is not", installed = FALSE))
    cmp_probe_result("genesis", p$path, p$version, detail = paste0("GWASTools=", utils::packageVersion("GWASTools")))
})

# cmp_parse_genesis(a, ids): an assocTestSingle() data.frame -> the standard columns; ids = variant ids by variant.id
cmp_parse_genesis <- function(a, ids) {
    a <- data.table::as.data.table(a)
    miss <- setdiff(c("variant.id", "n.obs", "Score", "Score.SE", "Score.Stat", "Score.pval", "Est", "Est.SE"), names(a)); if (length(miss)) ss_stop("the GENESIS result lacks ", paste(miss, collapse = ", "))
    spa <- "SPA.pval" %in% names(a)
    data.table::data.table(variant_id = ids[a$variant.id], beta = as.numeric(a$Est), se = as.numeric(a$Est.SE), stat = as.numeric(a$Score.Stat), df = 1,
        p = if (spa) as.numeric(a$SPA.pval) else as.numeric(a$Score.pval), p_base = as.numeric(a$Score.pval), n = as.integer(a$n.obs),
        mac = if ("MAC" %in% names(a)) as.numeric(a$MAC) else NA_real_,
        rule_spa = if (spa) as.integer(!is.na(a$SPA.pval) & !is.na(a$Score.pval) & a$SPA.pval != a$Score.pval) else NA_integer_)
}

# genesis_sparse_grm(grm, keep): the stratum's GRM as a sparse symmetric Matrix with dimnames = the kept sample indices
# (never densified). genesis_has_related_pair(cm): TRUE when any off-diagonal entry is non-zero, read from the stored
# entries only.
genesis_sparse_grm <- function(grm, keep) {
    cm <- Matrix::forceSymmetric(methods::as(grm[keep, keep, drop = FALSE], "CsparseMatrix"), uplo = "U")
    dimnames(cm) <- list(as.character(keep), as.character(keep))
    cm
}
genesis_has_related_pair <- function(cm) {
    tt <- methods::as(cm, "TsparseMatrix")
    any(tt@i != tt@j & tt@x != 0)
}

ss_cmp_genesis <- function(ds, trait, mode, args) {
    no <- cmp_require("genesis"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "GENESIS has no time-to-event model"))
    idx <- cmp_test_idx(ds, args); grm <- ss_read_grm(ds); spa <- type == "binary" && cmp_flag(args$spa, TRUE)
    # Score.SPA needs the R package SPAtest; without it the plain score test is run and every row says so (spa=off:...)
    spa_note <- if (type != "binary") NULL else if (!spa) "off:by_argument" else if (!ss_has_pkg("SPAtest")) "off:SPAtest_not_installed" else "on"
    spa <- identical(spa_note, "on")
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        # a GWASTools annotation with scanID, not a plain data.frame: assocTestSingle() on a GenotypeIterator matches the
        # null model's sample.id to the reader's scanID, and a data.frame null model has none
        # (covariates renamed cv_<name>: the annotation class reserves "sex" for M / F)
        cd <- as.data.frame(d[, cov, with = FALSE]); cov <- paste0("cv_", cov); names(cd) <- cov
        df <- GWASTools::ScanAnnotationDataFrame(data.frame(scanID = as.integer(keep), y = d$y, cd, check.names = FALSE))
        # the GRM stays a sparse Matrix (GENESIS accepts one as cov.mat): a dense copy is 800 MB at n = 10,000, and
        # the dense upper-triangle test below would allocate as much again
        cm <- genesis_sparse_grm(grm, keep)
        # No related pair in this stratum: the GRM is a multiple of the identity, so its variance component cannot be
        # told from the residual and AI-REML stops on a singular matrix. GENESIS is then fitted without cov.mat
        # (its own lm / glm null model), and every row says so (grm=none:no_related_pairs).
        rel <- genesis_has_related_pair(cm)
        nm <- GENESIS::fitNullModel(df, outcome = "y", covars = if (length(cov)) cov else NULL, cov.mat = if (rel) cm else NULL, family = if (type == "binary") "binomial" else "gaussian", verbose = FALSE)
        res <- list()
        for (lo in seq(1L, length(idx), by = 2000L)) {
            j <- lo:min(length(idx), lo + 1999L)
            G <- t(ss_dose(ss_read_hap(ds, idx[j]))[keep, , drop = FALSE])
            rd <- GWASTools::MatrixGenotypeReader(genotype = G, snpID = j, chromosome = as.integer(ds$variants$chr[idx[j]]), position = as.integer(ds$variants$pos[idx[j]]), scanID = as.integer(keep))
            it <- GWASTools::GenotypeBlockIterator(GWASTools::GenotypeData(rd), snpBlock = length(j))
            res[[length(res) + 1L]] <- GENESIS::assocTestSingle(it, null.model = nm, test = if (spa) "Score.SPA" else "Score", BPPARAM = BiocParallel::SerialParam(), verbose = FALSE)
        }
        r <- cmp_parse_genesis(data.table::rbindlist(res, fill = TRUE), ds$variants$variant_id[idx])
        r[, rule_other := cmp_kv(grm = if (rel) "pedigree" else "none:no_related_pairs", input = "hardcall", spa = spa_note, version = ss_cmp_probe("genesis")$version)]
        r
    })
}
