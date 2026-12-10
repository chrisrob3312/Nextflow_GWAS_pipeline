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
#                              --covariates a,b [--strata_file F --stratum S] --out_prefix P
#       -> P.keep (FID IID: the stratum's genotyped samples with every column the model needs; complete cases),
#          P.events.keep (the cases / events among them; binary and survival), P.pheno.tsv (IID, the outcome
#          column(s), the covariates; survival time from the origin), P.prepare.tsv (counts)
#   common_practice.R add_pcs  --pheno P.pheno.tsv --eigenvec F --n_pcs K --out F
#       -> the tool's phenotype file: P.pheno.tsv + PC1..PCK from plink2 --pca (within the stratum)
#   common_practice.R convert  --tool saige|spacox --raw F[,F...] [--orient F[,F...]] --counts F --counts_events F
#                              --stratum S --model M --n_events K --valid_mac_min 20 --valid_events_min 1
#                              --meta key=value [--meta ...] --output OUT.sumstats.gz
#       -> the standard table: STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL P_TOTAL_NORMAL
#          EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL, sorted on P_TOTAL, with its "## key=value" lines
#
# Alleles: every effect is per ALT, the ALT of the variant ID chr:pos:ref:alt (the bundle's .bim IDs; the naive
# route's IDs are set the same way). SAIGE's Allele2 and the counted allele of plink2 --export A are read from the
# tools' own output and turned to ALT; a row whose alleles match neither orientation is dropped and counted
# (## allele_mismatch=). Nothing is guessed from column order.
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
    for (c in covs) {
        if (!c %in% names(ph)) stop("prepare: covariate ", c, " is not in the phenotype file")
        v <- suppressWarnings(as.numeric(ph[[c]]))
        if (any(is.na(v) & !is.na(ph[[c]]) & nzchar(ph[[c]]) & ph[[c]] != "NA"))
            stop("prepare: covariate ", c, " is not numeric (the common-practice route takes numeric covariates; code a categorical one as 0/1 columns)")
        out[, (c) := v]
    }
    cc <- complete.cases(out)
    cnt$complete_cases <- sum(cc); out <- out[cc]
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
    # the tool's raw output, oriented to ALT
    if (tool == "saige") {
        raw <- rbindlist(lapply(splitc(need("raw")), fread), fill = TRUE)
        miss <- setdiff(c("CHR", "POS", "MarkerID", "Allele1", "Allele2", "BETA", "SE", "p.value"), names(raw))
        if (length(miss)) stop("convert: SAIGE output lacks ", paste(miss, collapse = ", "))
        r <- raw[, .(ID = as.character(MarkerID), A1 = Allele1, A2 = Allele2, BETA = as.numeric(BETA), SE = as.numeric(SE),
                     P = as.numeric(p.value), P_NORMAL = if ("p.value.NA" %in% names(raw)) as.numeric(p.value.NA) else NA_real_)]
        a <- split_id(r$ID); r[, `:=`(REF = a$REF, ALT = a$ALT)]
        r[, orient := fifelse(A2 == ALT & A1 == REF, 1L, fifelse(A2 == REF & A1 == ALT, -1L, NA_integer_))]
    } else if (tool == "spacox") {
        raw <- rbindlist(lapply(splitc(need("raw")), fread), fill = TRUE)
        orient <- rbindlist(lapply(splitc(need("orient")), fread), fill = TRUE)
        miss <- setdiff(c("SNP", "p.value.spa", "p.value.norm", "Stat", "Var"), names(raw))
        if (length(miss)) stop("convert: SPACox output lacks ", paste(miss, collapse = ", "))
        r <- raw[, .(ID = as.character(SNP), Stat = as.numeric(Stat), Var = as.numeric(Var), P = as.numeric(p.value.spa), P_NORMAL = as.numeric(p.value.norm))]
        r <- merge(r, orient[, .(ID = as.character(ID), COUNTED, STAT_COUNTED)], by = "ID", all.x = TRUE, sort = FALSE)
        a <- split_id(r$ID); r[, `:=`(REF = a$REF, ALT = a$ALT)]
        # SPACox reports the score on its own coding of the genotype (it may count the minor allele); the wrapper's
        # score on the COUNTED allele gives the sign, the magnitude is SPACox's: one-step BETA = Stat / Var, SE = 1 / sqrt(Var)
        r[, orient := fifelse(!is.na(COUNTED) & COUNTED == ALT, 1L, fifelse(!is.na(COUNTED) & COUNTED == REF, -1L, NA_integer_))]
        r[, BETA := sign(STAT_COUNTED) * abs(Stat) / Var]
        r[, SE := 1 / sqrt(Var)]
    } else stop("convert: --tool must be saige or spacox")
    n_raw <- nrow(r); n_mis <- sum(is.na(r$orient))
    if (n_mis > 0) cat("convert: ", n_mis, " row(s) whose alleles match neither REF/ALT of their ID: dropped\n", sep = "")
    r <- r[!is.na(orient)]
    r[, BETA := BETA * orient]
    # genotype counts on the analysed samples (plink2 --geno-counts), oriented to the ID's ALT
    gc <- function(f) {
        g <- fread(f); setnames(g, sub("^#", "", names(g)))
        need_cols <- c("ID", "REF", "ALT", "HOM_REF_CT", "HET_REF_ALT_CTS", "TWO_ALT_GENO_CTS")
        if (!all(need_cols %in% names(g))) stop("convert: ", f, " is not plink2 --geno-counts output (needs ", paste(need_cols, collapse = " "), ")")
        a <- split_id(g$ID)
        same <- g$ALT == a$ALT
        g[, .(ID, HOM_REF = fifelse(same, as.numeric(HOM_REF_CT), as.numeric(TWO_ALT_GENO_CTS)), HET = as.numeric(HET_REF_ALT_CTS),
              HOM_ALT = fifelse(same, as.numeric(TWO_ALT_GENO_CTS), as.numeric(HOM_REF_CT)))]
    }
    ca <- gc(need("counts"))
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
