# simstudy/comparators/spacox.R: SPACox, the saddlepoint Cox score test for unrelated people (cmp.spacox.strat / .mega)
# ============================================================================
# Time to event only; relatives are NOT modelled (a planted-fault comparator in cells with families).
# It runs the repository's own bin/run_spacox.R (the common-practice SPACox runner: null model
# SPACox::SPACox_Null_Model, plink2 --export A in chunks, SPACox::SPACox), one process per stratum, and converts its
# two tables as bin/common_practice.R "convert --tool spacox" does:
#   <out>.raw.tsv     SNP MAF missing.rate p.value.spa p.value.norm Stat Var z      (SPACox's own output)
#   <out>.orient.tsv  ID COUNTED FREQ_COUNTED STAT_COUNTED                           (which allele plink2 counted)
#   BETA = Stat / Var on the allele SPACox coded (its MAF tells which), turned to ALT; SE = 1 / sqrt(Var).
# run_spacox.R works one chromosome per call (--chrom) and never uses positions, so it is given a copy of the fileset
# whose .bim puts every tested variant on chromosome 1 (cmp_plink_onechr()): one null model per stratum, not 22.
#   Rscript bin/run_spacox.R --pheno F --time_col time --event_col event --covariates a,b --keep F --chrom 1
#                            --bfile PREFIX --out_prefix P --min_mac <mac_min> --threads 1        (its header)
# Arguments (args): mac_min (10).
# Status: NOT executed here (the R package SPACox is not installed); the converter is unit-tested on canned tables.
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

cmp_register_probe("spacox", function() {
    p <- cmp_pkg_probe("spacox", "SPACox"); if (p$status != "installed") return(p)
    if (is.na(ss_find_tool("plink2"))) return(cmp_probe_result("spacox", p$path, p$version, "SPACox is installed but plink2 (bin/run_spacox.R exports genotypes with it) is not on PATH", installed = FALSE))
    if (!file.exists(file.path(SS_REPO, "bin", "run_spacox.R"))) return(cmp_probe_result("spacox", p$path, p$version, "bin/run_spacox.R is missing from the code snapshot", installed = FALSE))
    cmp_probe_result("spacox", p$path, p$version, detail = "runner=bin/run_spacox.R")
})

# cmp_parse_spacox(raw_file, orient_file): bin/run_spacox.R's two tables -> the standard columns (effect for ALT = "A")
cmp_parse_spacox <- function(raw_file, orient_file) {
    raw <- data.table::fread(raw_file, sep = "\t", header = TRUE, na.strings = "NA"); ori <- data.table::fread(orient_file, sep = "\t", header = TRUE, na.strings = "NA", colClasses = list(character = c("ID", "COUNTED")))
    miss <- setdiff(c("SNP", "MAF", "p.value.spa", "p.value.norm", "Stat", "Var"), names(raw)); if (length(miss)) ss_stop(basename(raw_file), " lacks ", paste(miss, collapse = ", "))
    miss <- setdiff(c("ID", "COUNTED", "FREQ_COUNTED", "STAT_COUNTED"), names(ori)); if (length(miss)) ss_stop(basename(orient_file), " lacks ", paste(miss, collapse = ", "))
    if (!nrow(raw)) return(data.table::data.table(variant_id = character(0), p = numeric(0)))
    r <- merge(raw[, .(ID = as.character(SNP), MAF = as.numeric(MAF), Stat = as.numeric(Stat), Var = as.numeric(Var), P = as.numeric(p.value.spa), PN = as.numeric(p.value.norm))], ori, by = "ID", all.x = TRUE, sort = FALSE)
    if (anyNA(r$COUNTED)) ss_stop(sum(is.na(r$COUNTED)), " SPACox row(s) have no orientation row")
    # SPACox may code the genotype on its minor allele: its MAF equals the counted allele's frequency, or one minus it
    coded <- ifelse(abs(r$MAF - r$FREQ_COUNTED) + 1e-6 < abs(r$MAF - (1 - r$FREQ_COUNTED)), 1, ifelse(abs(r$MAF - (1 - r$FREQ_COUNTED)) + 1e-6 < abs(r$MAF - r$FREQ_COUNTED), -1, ifelse(sign(r$Stat) == sign(r$STAT_COUNTED), 1, -1)))
    beta <- cmp_orient(coded * r$Stat / r$Var, r$COUNTED)
    data.table::data.table(variant_id = r$ID, beta = beta, se = 1 / sqrt(r$Var), stat = beta * sqrt(r$Var), df = 1, p = r$P, p_base = r$PN, rule_spa = as.integer(!is.na(r$P) & !is.na(r$PN) & r$P != r$PN))
}

ss_cmp_spacox <- function(ds, trait, mode, args) {
    no <- cmp_require("spacox"); if (!is.null(no)) return(no)
    if (SS_TRAITS[[trait]] != "tte") return(ss_status("not_applicable", "SPACox is a time-to-event method"))
    bfile <- cmp_plink_onechr(ds, args); idx <- cmp_test_idx(ds, args); rscript <- file.path(R.home("bin"), "Rscript")
    cmp_by_stratum(ds, trait, args, function(keep, s, ph) {
        d <- cmp_pheno_table(ds, ph, keep, group_dummies = identical(args$pooling, "mega")); cov <- attr(d, "covars")
        pre <- file.path(args$tmpdir, paste0("spacox_", s)); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv"))
        cmp_exec(rscript, c(file.path(SS_REPO, "bin", "run_spacox.R"), "--pheno", f, "--time_col", "time", "--event_col", "event", if (length(cov)) c("--covariates", paste(cov, collapse = ",")),
                            "--keep", cmp_keep_file(ds, keep, paste0(pre, ".keep")), "--chrom", "1", "--bfile", bfile, "--out_prefix", pre, "--min_mac", cmp_num(args$mac_min, 10), "--threads", "1"),
                 paste0(pre, ".stdout"), "bin/run_spacox.R", env = paste0("PLINK2=", ss_find_tool("plink2")))
        r <- cmp_parse_spacox(cmp_need_file(paste0(pre, ".raw.tsv"), "run_spacox.R"), cmp_need_file(paste0(pre, ".orient.tsv"), "run_spacox.R"))
        mc <- cmp_mac(ds, idx, keep, ph); j <- match(r$variant_id, ds$variants$variant_id[idx])
        r[, `:=`(n = length(keep), mac = mc$mac[j], mac_events = mc$mac_events[j], rule_other = cmp_kv(input = "hardcall", relatives = "ignored"))]
        r
    })
}
