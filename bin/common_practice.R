#!/usr/bin/env Rscript
# ============================================================================
# common_practice.R: the data steps of the COMMON-PRACTICE association engine (10 Dec 2026)
# ============================================================================
# The common-practice engine (bin/common_practice_gwas.sh) is the comparator of the owner's 2 x 2 design:
# harmonization {naive merge-first, ours} x association engine {common practice, ours}. It runs, per GrafAnc
# stratum, SAIGE (binary / quantitative) or SPACox (time-to-event) with sex, age at diagnosis and PCs computed
# within the stratum, and writes the SAME table our engine writes with --assoc_model standard
# (docs/SUMSTATS_SCHEMA.md), so every reader downstream (meta_analyze_strata.R, the plots, lead_snp_comparison.sh,
# bin/compare_2x2.R) takes it unchanged. This script holds the three data steps; the tools run in the shell script.
#
#   common_practice.R prepare  --pheno F --fam F --trait T --model binary|quantitative|survival
#                              [--time_col C --event_col C --time_origin diagnosis|eoi --eoi_col C]
#                              --covariates a,b [--factor_covariates col:ref|col:@largest,...] [--cox_strata C]
#                              [--strata_file F --stratum S] --out_prefix P
#       -> P.keep (FID IID: the stratum's genotyped samples with every column the model needs; complete cases),
#          P.events.keep (the cases / events among them; binary and survival), P.pheno.tsv (IID, the outcome
#          column(s), the covariates; survival time from the origin), P.covariates.txt (the covariate names the tools
#          get: --covariates, then each factor's 0/1 indicator columns <col>_<level>), P.prepare.tsv (counts)
#       --factor_covariates: categorical columns as 0/1 indicators against the reference level (the syntax of our
#       engine's FACTOR_COVARIATES: cyto_risk:favorable; col:@largest = the level with the most analysed samples).
#       --cox_strata (survival only): a column the Cox null model is stratified on (SPACox's formula + strata(C), as our
#       engine's COX_STUDY_TERM=strata on study_group); kept in P.pheno.tsv as text.
#   common_practice.R add_pcs  --pheno P.pheno.tsv --eigenvec F --n_pcs K --out F
#       -> the tool's phenotype file: P.pheno.tsv + PC1..PCK from plink2 --pca (within the stratum)
#   common_practice.R convert  --tool saige|spacox --raw F[,F...] [--orient F[,F...]] --counts F[,F...] --counts_events F[,F...]
#                              [--id_prefix chr|none]
#                              --stratum S --model M --n_events K --valid_mac_min 20 --valid_events_min 1
#                              --meta key=value [--meta ...] --output OUT.sumstats.gz
#       -> the standard table: STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL P_TOTAL_NORMAL
#          EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL, sorted on P_TOTAL, with its "## key=value" lines
#
# Alleles: every effect is per ALT, the ALT of the variant ID chr:pos:ref:alt (the bundle's .bim IDs; the naive
# route's IDs are set the same way). SAIGE's Allele2 and the counted allele of plink2 --export A are read from the
# tools' own output and turned to ALT; a row whose alleles match neither orientation is dropped and counted
# (## allele_mismatch=). Nothing is guessed from column order. With dosage VCFs (--dosage_vcf of the shell script) the
# counts come from the same VCFs, their IDs set to <id_prefix><chr>:<pos>:<ref>:<alt>; a SAIGE MarkerID that is not
# one of them (an rsID, ".") is matched by CHR, POS and its two alleles in either order (--id_prefix).
# SPACox: it may code a variant on its minor allele, so the sign of its Stat is turned to the counted allele by comparing
# its MAF with the counted allele's frequency on the same samples (FREQ_COUNTED of run_spacox.R); only at a frequency of
# 0.5, where the two cannot be told apart, the sign of the wrapper's own score on the counted dose (STAT_COUNTED) decides.
# ============================================================================
suppressPackageStartupMessages(library(data.table))
local({
    f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
    source(file.path(if (length(f) > 0) dirname(normalizePath(f[1])) else "bin", "sumstats_io.R"))
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: common_practice.R prepare|add_pcs|convert --option value ...")
mode <- args[1]
opt <- list(); metas <- character()
i <- 2
while (i <= length(args)) {
    k <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || i == length(args)) stop("option ", args[i], " has no value")
    v <- args[i + 1]
    if (k == "meta") metas <- c(metas, v) else opt[[k]] <- v
    i <- i + 2
}
need <- function(k) { if (is.null(opt[[k]]) || !nzchar(opt[[k]])) stop(mode, ": --", k, " is required"); opt[[k]] }
num_opt <- function(k, d) if (is.null(opt[[k]])) d else as.numeric(opt[[k]])
splitc <- function(x) if (is.null(x) || !nzchar(x)) character() else strsplit(x, ",", fixed = TRUE)[[1]]

# ---------------------------------------------------------------------------------------------------------
if (mode == "prepare") {
    model <- need("model")
    if (!model %in% c("binary", "quantitative", "survival")) stop("prepare: --model must be binary, quantitative or survival")
    trait <- need("trait"); covs <- splitc(opt$covariates)
    ph <- fread(need("pheno"), colClasses = "character")
    idc <- intersect(c("sample_id", "IID"), names(ph))[1]
    if (is.na(idc)) stop("prepare: ", opt$pheno, " has neither a sample_id nor an IID column")
    fam <- fread(need("fam"), header = FALSE, colClasses = "character")
    cnt <- list(fam = nrow(fam))
    ph <- ph[get(idc) %chin% fam$V2]
    cnt$genotyped_with_phenotype <- nrow(ph)
    if (!is.null(opt$strata_file) && nzchar(opt$strata_file)) {
        st <- fread(opt$strata_file, colClasses = "character")
        if (!all(c("sample_id", "stratum") %in% names(st))) stop("prepare: ", opt$strata_file, " needs columns sample_id and stratum")
        stratum <- need("stratum")
        if (!stratum %in% st$stratum) stop("prepare: stratum ", stratum, " is not in ", opt$strata_file, " (it has: ", paste(sort(unique(st$stratum)), collapse = ", "), ")")
        ph <- ph[get(idc) %chin% st$sample_id[st$stratum == stratum]]
        cnt$in_stratum <- nrow(ph)
    }
    if (model == "survival") {
        tc <- need("time_col"); ec <- need("event_col")
        for (c in c(tc, ec)) if (!c %in% names(ph)) stop("prepare: survival trait ", trait, ": column ", c, " is not in the phenotype file")
        tt <- suppressWarnings(as.numeric(ph[[tc]])); ev <- suppressWarnings(as.integer(ph[[ec]]))
        if (identical(opt$time_origin, "eoi")) {
            eo <- need("eoi_col"); if (!eo %in% names(ph)) stop("prepare: --time_origin eoi needs column ", eo)
            tt <- tt - suppressWarnings(as.numeric(ph[[eo]]))
            tt[!is.na(tt) & tt <= 0] <- NA          # event or censoring at or before the landmark: left out, as our engine does
        }
        if (any(!is.na(ev) & !ev %in% c(0L, 1L))) stop("prepare: ", ec, " must be 0/1")
        out <- data.table(IID = ph[[idc]], time = tt, event = ev)
        setnames(out, c("time", "event"), c(tc, ec))
        outcome <- c(tc, ec)
    } else {
        if (!trait %in% names(ph)) stop("prepare: trait column ", trait, " is not in the phenotype file")
        y <- suppressWarnings(as.numeric(ph[[trait]]))
        if (model == "binary" && any(!is.na(y) & !y %in% c(0, 1))) stop("prepare: binary trait ", trait, " must be 0/1")
        out <- data.table(IID = ph[[idc]], y = y); setnames(out, "y", trait); outcome <- trait
    }
    fspec <- splitc(opt$factor_covariates)
    fcols <- sub(":.*$", "", fspec); fref <- ifelse(grepl(":", fspec), sub("^[^:]*:", "", fspec), "@largest")
    if (any(!nzchar(fcols) | !nzchar(fref))) stop("prepare: --factor_covariates takes col:reference_level or col:@largest (got ", opt$factor_covariates, ")")
    covs <- setdiff(covs, fcols)            # a factor named in --covariates too is coded as a factor
    for (c in covs) {
        if (!c %in% names(ph)) stop("prepare: covariate ", c, " is not in the phenotype file")
        v <- suppressWarnings(as.numeric(ph[[c]]))
        if (any(is.na(v) & !is.na(ph[[c]]) & nzchar(ph[[c]]) & ph[[c]] != "NA"))
            stop("prepare: covariate ", c, " is not numeric (give a categorical covariate with --factor_covariates ", c, ":<reference level>)")
        out[, (c) := v]
    }
    na_txt <- function(v) { v[!is.na(v) & (!nzchar(v) | v == "NA")] <- NA; v }
    for (c in fcols) {
        if (!c %in% names(ph)) stop("prepare: factor covariate ", c, " is not in the phenotype file")
        out[, (paste0(".f.", c)) := na_txt(ph[[c]])]
    }
    sc <- opt$cox_strata
    if (!is.null(sc) && nzchar(sc)) {
        if (model != "survival") stop("prepare: --cox_strata is for a survival trait only (give ", sc, " to a binary or quantitative trait with --factor_covariates)")
        if (!sc %in% names(ph)) stop("prepare: --cox_strata column ", sc, " is not in the phenotype file")
        if (sc %in% names(out)) stop("prepare: --cox_strata ", sc, " is also a covariate or outcome")
        out[, (sc) := na_txt(ph[[sc]])]
    }
    cc <- complete.cases(out)
    cnt$complete_cases <- sum(cc); out <- out[cc]
    # the factors as 0/1 indicators on the analysed samples (complete cases); the reference level gets none
    ind_names <- character()
    for (j in seq_along(fcols)) {
        c <- fcols[j]; v <- out[[paste0(".f.", c)]]; tab <- sort(table(v), decreasing = TRUE)
        ref <- if (fref[j] == "@largest") names(tab)[1] else fref[j]
        if (!ref %in% names(tab)) stop("prepare: factor covariate ", c, ": reference level '", ref, "' is not among the analysed samples' levels (",
                                       paste(names(tab), collapse = ", "), ")")
        for (lv in setdiff(sort(names(tab)), ref)) {
            nm <- make.names(paste0(c, "_", lv))
            if (nm %in% names(out)) stop("prepare: factor covariate ", c, ": indicator column ", nm, " already exists")
            out[, (nm) := as.integer(v == lv)]; ind_names <- c(ind_names, nm)
        }
        cnt[[paste0("factor_", c)]] <- paste0("reference ", ref, "; ", paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = " "))
        out[, (paste0(".f.", c)) := NULL]
    }
    writeLines(c(covs, ind_names), paste0(opt$out_prefix, ".covariates.txt"))
    fid <- fam$V1[match(out$IID, fam$V2)]
    fwrite(data.table(FID = fid, IID = out$IID), paste0(opt$out_prefix, ".keep"), sep = "\t", col.names = FALSE, quote = FALSE)
    if (model != "quantitative") {
        e <- if (model == "survival") out[[outcome[2]]] == 1 else out[[outcome]] == 1
        cnt$events <- sum(e)
        fwrite(data.table(FID = fid[e], IID = out$IID[e]), paste0(opt$out_prefix, ".events.keep"), sep = "\t", col.names = FALSE, quote = FALSE)
    } else cnt$events <- NA
    fwrite(out, paste0(opt$out_prefix, ".pheno.tsv"), sep = "\t", na = "NA", quote = FALSE)
    fwrite(data.frame(key = names(cnt), value = unlist(cnt)), paste0(opt$out_prefix, ".prepare.tsv"), sep = "\t")
    cat(sprintf("prepare: %s / %s: %d genotyped with a phenotype row, %d complete cases, events/cases %s\n",
                trait, if (is.null(opt$stratum)) "all" else opt$stratum, cnt$genotyped_with_phenotype, cnt$complete_cases, cnt$events))
    quit(status = 0)
}

# ---------------------------------------------------------------------------------------------------------
if (mode == "add_pcs") {
    ph <- fread(need("pheno")); k <- as.integer(need("n_pcs"))
    ev <- fread(need("eigenvec"))
    setnames(ev, sub("^#", "", names(ev)))
    pcs <- paste0("PC", seq_len(k))
    if (!all(c("IID", pcs) %in% names(ev))) stop("add_pcs: ", opt$eigenvec, " lacks IID or ", paste(setdiff(pcs, names(ev)), collapse = ","))
    ev <- ev[, c("IID", pcs), with = FALSE]; ev[, IID := as.character(IID)]; ph[, IID := as.character(IID)]
    drop <- intersect(pcs, names(ph)); if (length(drop)) ph[, (drop) := NULL]   # the stratum's own PCs replace any shipped
    out <- merge(ph, ev, by = "IID", sort = FALSE)
    if (nrow(out) != nrow(ph)) stop("add_pcs: ", nrow(ph) - nrow(out), " sample(s) of the phenotype file have no PCs in ", opt$eigenvec)
    fwrite(out, need("out"), sep = "\t", na = "NA", quote = FALSE)
    quit(status = 0)
}

# ---------------------------------------------------------------------------------------------------------
if (mode == "convert") {
    tool <- need("tool"); model <- need("model"); stratum <- need("stratum")
    vmac <- num_opt("valid_mac_min", 20); vev <- num_opt("valid_events_min", 1)
    split_id <- function(id) {
        p <- tstrsplit(id, ":", fixed = TRUE)
        if (length(p) < 4) stop("convert: variant IDs must be chr:pos:ref:alt (e.g. ", id[1], ")")
        list(REF = p[[3]], ALT = p[[4]])
    }
    # genotype counts on the analysed samples (plink2 --geno-counts), oriented to the ID's ALT
    gc <- function(fs) {
        g <- rbindlist(lapply(splitc(fs), function(f) { x <- fread(f); setnames(x, sub("^#", "", names(x))); x }), fill = TRUE)
        need_cols <- c("ID", "REF", "ALT", "HOM_REF_CT", "HET_REF_ALT_CTS", "TWO_ALT_GENO_CTS")
        if (!all(need_cols %in% names(g))) stop("convert: ", fs, " is not plink2 --geno-counts output (needs ", paste(need_cols, collapse = " "), ")")
        g <- g[!duplicated(ID)]
        a <- split_id(g$ID)
        same <- g$ALT == a$ALT
        g[, .(ID, HOM_REF = fifelse(same, as.numeric(HOM_REF_CT), as.numeric(TWO_ALT_GENO_CTS)), HET = as.numeric(HET_REF_ALT_CTS),
              HOM_ALT = fifelse(same, as.numeric(TWO_ALT_GENO_CTS), as.numeric(HOM_REF_CT)))]
    }
    ca <- gc(need("counts"))
    # the tool's raw output, oriented to ALT
    if (tool == "saige") {
        raw <- rbindlist(lapply(splitc(need("raw")), fread, colClasses = list(character = c("MarkerID", "Allele1", "Allele2", "CHR"))), fill = TRUE)
        miss <- setdiff(c("CHR", "POS", "MarkerID", "Allele1", "Allele2", "BETA", "SE", "p.value"), names(raw))
        if (length(miss)) stop("convert: SAIGE output lacks ", paste(miss, collapse = ", "))
        r <- raw[, .(ID = as.character(MarkerID), CHR = as.character(CHR), POS = as.character(POS), A1 = Allele1, A2 = Allele2, BETA = as.numeric(BETA), SE = as.numeric(SE),
                     P = as.numeric(p.value), P_NORMAL = if ("p.value.NA" %in% names(raw)) as.numeric(p.value.NA) else NA_real_)]
        if (!is.null(opt$id_prefix)) {
            # a MarkerID the counts do not have (an rsID or "." of a VCF): CHR:POS and the two alleles, in either order
            px <- if (opt$id_prefix == "none") "" else opt$id_prefix
            base <- paste0(px, sub("^chr", "", r$CHR), ":", r$POS, ":")
            f1 <- paste0(base, r$A1, ":", r$A2); f2 <- paste0(base, r$A2, ":", r$A1)
            re <- !r$ID %chin% ca$ID
            r[re, ID := fifelse(f1[re] %chin% ca$ID, f1[re], fifelse(f2[re] %chin% ca$ID, f2[re], ID))]
            cat("convert: ", sum(re), " SAIGE MarkerID(s) not in the counts matched by CHR:POS and alleles: ", sum(re & r$ID %chin% ca$ID), "\n", sep = "")
        }
        bad_id <- lengths(strsplit(r$ID, ":", fixed = TRUE)) < 4
        if (any(bad_id)) {
            if (is.null(opt$id_prefix)) stop("convert: variant IDs must be chr:pos:ref:alt (e.g. ", r$ID[bad_id][1], ")")
            r <- r[!bad_id]; cat("convert: ", sum(bad_id), " SAIGE row(s) with no counted variant at their position and alleles: dropped\n", sep = "")
        }
        a <- split_id(r$ID); r[, `:=`(REF = a$REF, ALT = a$ALT)]
        r[, orient := fifelse(A2 == ALT & A1 == REF, 1L, fifelse(A2 == REF & A1 == ALT, -1L, NA_integer_))]
    } else if (tool == "spacox") {
        raw <- rbindlist(lapply(splitc(need("raw")), fread), fill = TRUE)
        orient <- rbindlist(lapply(splitc(need("orient")), fread), fill = TRUE)
        miss <- setdiff(c("SNP", "MAF", "p.value.spa", "p.value.norm", "Stat", "Var"), names(raw))
        if (length(miss)) stop("convert: SPACox output lacks ", paste(miss, collapse = ", "))
        r <- raw[, .(ID = as.character(SNP), MAF = as.numeric(MAF), Stat = as.numeric(Stat), Var = as.numeric(Var), P = as.numeric(p.value.spa), P_NORMAL = as.numeric(p.value.norm))]
        if (!"FREQ_COUNTED" %in% names(orient)) stop("convert: ", opt$orient, " has no FREQ_COUNTED column (written by bin/run_spacox.R)")
        r <- merge(r, orient[, .(ID = as.character(ID), COUNTED, STAT_COUNTED, FREQ_COUNTED)], by = "ID", all.x = TRUE, sort = FALSE)
        a <- split_id(r$ID); r[, `:=`(REF = a$REF, ALT = a$ALT)]
        # SPACox's Stat is the score of ITS coding of the genotype: the counted dose, or 2 - dose when it recodes to the
        # minor allele. Which one it used shows in its MAF: the counted allele's frequency, or one minus it.
        r[, coded := fifelse(abs(MAF - FREQ_COUNTED) + 1e-6 < abs(MAF - (1 - FREQ_COUNTED)), 1,
                     fifelse(abs(MAF - (1 - FREQ_COUNTED)) + 1e-6 < abs(MAF - FREQ_COUNTED), -1,
                             fifelse(sign(Stat) == sign(STAT_COUNTED), 1, -1)))]
        r[, orient := fifelse(!is.na(COUNTED) & COUNTED == ALT, 1L, fifelse(!is.na(COUNTED) & COUNTED == REF, -1L, NA_integer_))]
        # one-step estimate per counted allele: BETA = Stat / Var, SE = 1 / sqrt(Var)
        r[, BETA := coded * Stat / Var]
        r[, SE := 1 / sqrt(Var)]
    } else stop("convert: --tool must be saige or spacox")
    n_raw <- nrow(r); n_mis <- sum(is.na(r$orient))
    if (n_mis > 0) cat("convert: ", n_mis, " row(s) whose alleles match neither REF/ALT of their ID: dropped\n", sep = "")
    r <- r[!is.na(orient)]
    r[, BETA := BETA * orient]
    r <- merge(r, ca, by = "ID", all.x = TRUE, sort = FALSE)
    if (any(is.na(r$HET))) stop("convert: ", sum(is.na(r$HET)), " tested variant(s) have no genotype counts (e.g. ", r$ID[is.na(r$HET)][1], ")")
    r[, N := HOM_REF + HET + HOM_ALT]
    r[, ALT_CT := HET + 2 * HOM_ALT]
    r[, MAC_STRATUM := pmin(ALT_CT, 2 * N - ALT_CT)]
    r[, EAF := ALT_CT / (2 * N)]
    alt_minor <- r$ALT_CT <= 2 * r$N - r$ALT_CT
    r[, CARRIERS := HET + fifelse(alt_minor, HOM_ALT, HOM_REF)]
    n_events <- num_opt("n_events", NA)
    if (model == "quantitative") {
        r[, EV_CARRIER_TOTAL := NA_real_]
        r[, TESTABLE_TOTAL := fifelse(is.na(P), NA_integer_, as.integer(MAC_STRATUM >= vmac))]
    } else {
        ce <- gc(need("counts_events"))
        r <- merge(r, ce[, .(ID, eHOM_REF = HOM_REF, eHET = HET, eHOM_ALT = HOM_ALT)], by = "ID", all.x = TRUE, sort = FALSE)
        for (c in c("eHOM_REF", "eHET", "eHOM_ALT")) r[is.na(get(c)), (c) := 0]
        r[, EV_CARRIER_TOTAL := eHET + fifelse(ALT_CT <= 2 * N - ALT_CT, eHOM_ALT, eHOM_REF)]
        if (is.na(n_events)) stop("convert: --n_events is required for a ", model, " trait")
        # the validity floor, as our engine: MAC and the EXPECTED events among the minor-allele carriers (carriers x events / N)
        r[, TESTABLE_TOTAL := fifelse(is.na(P), NA_integer_, as.integer(MAC_STRATUM >= vmac & CARRIERS * n_events / N >= vev))]
    }
    r[, P_TOTAL_NORMAL := fifelse(is.na(P_NORMAL), fifelse(SE > 0, 2 * pnorm(-abs(BETA / SE)), NA_real_), P_NORMAL)]
    # SE_P_TOTAL (decision SP-4): the SE that agrees with the reported p; the model SE where none does
    q <- qnorm(1 - r$P / 2)
    r[, SE_P_TOTAL := fifelse(!is.na(P) & P > 0 & P < 1 & BETA != 0 & is.finite(q) & q > 0, abs(BETA) / q, SE)]
    pos <- as.integer(tstrsplit(r$ID, ":", fixed = TRUE)[[2]])
    chr <- sub("^chr", "", tstrsplit(r$ID, ":", fixed = TRUE)[[1]])
    out <- data.table(STRATUM = stratum, CHR = chr, POS = pos, ID = r$ID, REF = r$REF, ALT = r$ALT, N = r$N,
                      MAC_STRATUM = r$MAC_STRATUM, EAF = signif(r$EAF, 6), BETA_TOTAL = r$BETA, SE_TOTAL = r$SE, P_TOTAL = r$P,
                      P_TOTAL_NORMAL = r$P_TOTAL_NORMAL, EV_CARRIER_TOTAL = r$EV_CARRIER_TOTAL, TESTABLE_TOTAL = r$TESTABLE_TOTAL,
                      SE_P_TOTAL = r$SE_P_TOTAL)
    setorderv(out, "P_TOTAL", na.last = TRUE)
    meta <- c(stratum = stratum, model = model)
    for (m in metas) { kv <- regmatches(m, regexpr("=", m), invert = TRUE)[[1]]; meta[kv[1]] <- kv[2] }
    meta["allele_mismatch"] <- paste0(n_mis, " of ", n_raw, " tool output row(s) dropped: alleles match neither REF/ALT of the ID")
    meta["validity_floor"] <- if (model == "quantitative") paste0("TESTABLE_TOTAL = MAC_STRATUM >= ", vmac) else
        paste0("TESTABLE_TOTAL = MAC_STRATUM >= ", vmac, " and expected events among minor-allele carriers (carriers x events / N) >= ", vev)
    fwrite_sumstats(out, need("output"), meta)
    cat(sprintf("convert: %s %s: %d variant(s) written to %s (%d dropped on alleles); P_TOTAL < 5e-8: %d\n",
                tool, stratum, nrow(out), opt$output, n_mis, sum(out$P_TOTAL < 5e-8, na.rm = TRUE)))
    quit(status = 0)
}
stop("unknown mode '", mode, "' (prepare, add_pcs or convert)")
