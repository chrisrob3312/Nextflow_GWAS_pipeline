# ============================================================================
# coloc_match.R: column standardisation, GWAS-QTL variant matching with allele alignment, and
# reading coloc's native output. Sourced by bin/run_colocalization.R (from the same directory);
# unit-tested by tests/test_coloc_match.R. Needs data.table only.
# ============================================================================
# 9 Dec 2026 (post-GWAS audit at bbe6e00):
#  - the QTL gene column is `gene` everywhere: PREPARE_QTL_DATA used to rename it to gene_id while
#    run_colocalization.R read qtl$gene (NULL), so no gene was ever tested. qtl_standardize() takes
#    gene / gene_id / phenotype_id / ... and names it `gene`, and stops when there is none;
#  - GWAS and QTL variants were matched on the ID string only, with no allele check: a QTL whose
#    alleles are the GWAS's swapped kept the wrong beta sign (coloc.susie and SMR use the sign).
#    match_gwas_qtl() joins on chr:pos and aligns alleles (see there), and counts per gene what was
#    matched, flipped and dropped, and why;
#  - coloc.susie returns a data.table summary (one row per credible-set pair), not the named vector
#    coloc.abf returns: res$summary["PP.H4.abf"] errored on it. coloc_extract() reads both shapes and
#    returns every summary row and the per-SNP posteriors (SNP.PP.H4).
# 9 Dec 2026 (review of the above):
#  - the dataset label takes the `ancestry` column too (bin/harmonize_qtl.R writes it): two ancestries of
#    one source and tissue were one unit, every shared variant twice, all dropped as duplicates;
#  - every engine's native header is read (subworkflows/gwas/main.nf): REGENIE (CHROM GENPOS ID ALLELE0
#    ALLELE1 A1FREQ; ALLELE1 = effect), SAIGE (CHR POS MarkerID Allele1 Allele2 AF_Allele2; BETA is for
#    Allele2), BOLT-LMM (SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ; GENPOS there is cM, BP is the position),
#    plink2 (#CHROM POS ID REF ALT A1 A1_FREQ; a logistic run writes OR and LOG(OR)_SE). REGENIE's GENPOS
#    was not read as the position, so the default engine fell back to ID-only matching, alleles unchecked;
#  - the GWAS and the QTL keep their own MAF (maf_gwas, maf_qtl): coloc gets each dataset's own.
# ============================================================================
suppressPackageStartupMessages(library(data.table))

# first column of dt named in `candidates` (in that order), or NA
first_col <- function(dt, candidates) {
    hit <- candidates[candidates %in% names(dt)]
    if (length(hit)) hit[1] else NA_character_
}

norm_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

COMPLEMENT <- c(A = "T", T = "A", C = "G", G = "C")
complement_allele <- function(a) {
    a <- toupper(as.character(a))
    out <- rep(NA_character_, length(a))
    snv <- !is.na(a) & nchar(a) == 1L & a %in% names(COMPLEMENT)
    out[snv] <- COMPLEMENT[a[snv]]
    out
}
# A/T and C/G SNVs: the strand cannot be told from the alleles
is_ambiguous <- function(a1, a2) {
    a1 <- toupper(a1); a2 <- toupper(a2)
    !is.na(a1) & !is.na(a2) & nchar(a1) == 1L & nchar(a2) == 1L & complement_allele(a1) == a2
}

# ---------------------------------------------------------------------------
# GWAS: snp, beta, se, pval, maf, and (when present) chr, pos, ea (effect allele), oa (other allele)
# ---------------------------------------------------------------------------
# (pos: GENPOS last, after BP: in BOLT-LMM GENPOS is the genetic position in cM and BP the base pair;
#  in REGENIE GENPOS is the base pair and there is no BP. pval: REGENIE has LOG10P only, which is not a P)
GWAS_COLS <- list(
    snp  = c("SNP", "variant_id", "ID", "rsid", "MarkerName", "MarkerID", "snp"),
    beta = c("BETA", "beta", "b", "effect"),
    se   = c("SE", "se", "stderr"),
    pval = c("P", "pvalue", "p.value", "P_JOINT", "P_BOLT_LMM", "P_BOLT_LMM_INF", "pval"),
    maf  = c("MAF", "maf", "eaf", "A1_FREQ", "A1FREQ", "AF_Allele2", "ALT_FREQS", "AF"),
    chr  = c("CHR", "chr", "#CHROM", "CHROM", "chromosome"),
    pos  = c("POS", "BP", "pos", "position", "base_pair_location", "GENPOS")
)
gwas_standardize <- function(gwas) {
    gwas <- copy(gwas)
    # plink2 --glm logistic (no 'beta' modifier: this pipeline's PLINK2_GWAS for a binary trait) writes
    # OR and LOG(OR)_SE: beta = log(OR), se = LOG(OR)_SE
    if (!any(GWAS_COLS$beta %in% names(gwas)) && all(c("OR", "LOG(OR)_SE") %in% names(gwas))) {
        gwas[, BETA := log(as.numeric(OR))]
        setnames(gwas, "LOG(OR)_SE", "SE")
    }
    for (ct in names(GWAS_COLS)) {
        f <- first_col(gwas, GWAS_COLS[[ct]])
        if (!is.na(f) && f != ct) {
            if (ct %in% names(gwas)) gwas[, (ct) := NULL]
            setnames(gwas, f, ct)
        }
    }
    # Effect / other allele. plink2 writes REF ALT A1 (A1 = the tested allele, either of them);
    # this pipeline's tables write REF ALT with ALT the effect allele
    if (all(c("Allele1", "Allele2") %in% names(gwas))) {
        # SAIGE: BETA is the effect of Allele2; Allele1 is the other allele (never the reverse)
        gwas[, ea := toupper(Allele2)]
        gwas[, oa := toupper(Allele1)]
    } else if ("A1" %in% names(gwas) && all(c("REF", "ALT") %in% names(gwas)) && !"A2" %in% names(gwas)) {
        gwas[, ea := toupper(A1)]
        gwas[, oa := fifelse(toupper(A1) == toupper(ALT), toupper(REF), fifelse(toupper(A1) == toupper(REF), toupper(ALT), NA_character_))]
    } else {
        e <- first_col(gwas, c("EA", "effect_allele", "ALLELE1", "A1", "ALT", "alt"))
        o <- first_col(gwas, c("OA", "other_allele", "ALLELE0", "A2", "REF", "ref"))
        # set(), not gwas[, ea := toupper(get(e))]: inside j a column literally named `e` or `o` would be read
        # in place of these locals (9 Dec 2026 review: data.table scoping)
        if (!is.na(e) && !is.na(o)) { set(gwas, j = "ea", value = toupper(gwas[[e]])); set(gwas, j = "oa", value = toupper(gwas[[o]])) }
    }
    if ("maf" %in% names(gwas)) gwas[, maf := pmin(as.numeric(maf), 1 - as.numeric(maf))]
    if (!"snp" %in% names(gwas) && all(c("chr", "pos", "ea", "oa") %in% names(gwas)))
        gwas[, snp := paste(norm_chr(chr), pos, oa, ea, sep = ":")]
    gwas
}

# ---------------------------------------------------------------------------
# QTL: gene, beta, se, and variant_id / chr / pos / ref / alt (alt = the effect allele), pvalue, maf,
# dataset (the study label: never pooled across studies), tissue
# ---------------------------------------------------------------------------
QTL_COLS <- list(
    gene       = c("gene", "gene_id", "phenotype_id", "Gene", "GENE", "phe_id", "molecular_trait_id"),
    variant_id = c("variant_id", "SNP", "rsid", "variant", "snp", "snp_id"),
    chr        = c("chr", "CHR", "chromosome", "#CHROM", "chrom"),
    pos        = c("pos", "POS", "position", "BP", "bp"),
    ref        = c("ref", "REF", "other_allele", "A2"),
    alt        = c("alt", "ALT", "effect_allele", "A1"),
    beta       = c("beta", "BETA", "slope", "effect"),
    se         = c("se", "SE", "slope_se", "stderr"),
    pvalue     = c("pvalue", "P", "pval", "pval_nominal", "p_value", "p.value"),
    maf        = c("maf", "MAF", "af", "eaf"),
    n          = c("n", "N", "n_samples", "sample_size", "NrSamples"),
    dataset    = c("dataset", "source_dataset", "source")
)
qtl_standardize <- function(qtl, default_dataset, file = "QTL table") {
    qtl <- copy(qtl)
    for (ct in names(QTL_COLS)) {
        f <- first_col(qtl, QTL_COLS[[ct]])
        if (!is.na(f) && f != ct) {
            if (ct %in% names(qtl)) qtl[, (ct) := NULL]
            setnames(qtl, f, ct)
        }
    }
    need <- c("gene", "beta", "se")
    miss <- setdiff(need, names(qtl))
    if (length(miss))
        stop(file, " has no ", paste(miss, collapse = " / "), " column (looked for ",
             paste(vapply(QTL_COLS[miss], paste, "", collapse = "|"), collapse = "; "), "; it has: ",
             paste(head(names(qtl), 20), collapse = ", "), ")", call. = FALSE)
    if (!"variant_id" %in% names(qtl) && !all(c("chr", "pos") %in% names(qtl)))
        stop(file, " has neither a variant ID column nor chr + pos: its variants cannot be matched to the GWAS", call. = FALSE)
    qtl[, gene := as.character(gene)]
    if (!"dataset" %in% names(qtl)) qtl[, dataset := default_dataset]
    qtl[is.na(dataset) | !nzchar(as.character(dataset)), dataset := default_dataset]
    qtl[, dataset := as.character(dataset)]
    # one study with several tissues / cell types, or several ancestry strata, is several datasets
    # (dataset/tissue/ancestry); an ancestry already in the label (PREPARE_QTL_DATA's name) is not repeated
    if ("tissue" %in% names(qtl)) qtl[!is.na(tissue) & nzchar(as.character(tissue)), dataset := paste0(dataset, "/", tissue)]
    if ("ancestry" %in% names(qtl)) {
        anc <- as.character(qtl$ancestry)
        has_anc <- !is.na(anc) & nzchar(anc) & toupper(anc) != "NA"
        already <- has_anc & vapply(seq_along(anc), function(i) toupper(anc[i]) %in% toupper(strsplit(qtl$dataset[i], "[/_.:-]")[[1]]), logical(1))
        add <- has_anc & !already
        if (any(add)) qtl[add, dataset := paste0(dataset, "/", anc[add])]
    }
    if ("maf" %in% names(qtl)) qtl[, maf := pmin(as.numeric(maf), 1 - as.numeric(maf))]
    if (!"variant_id" %in% names(qtl)) qtl[, variant_id := paste(norm_chr(chr), pos, if ("ref" %in% names(qtl)) ref else "", if ("alt" %in% names(qtl)) alt else "", sep = ":")]
    qtl[, variant_id := as.character(variant_id)]
    qtl
}

# ---------------------------------------------------------------------------
# match_gwas_qtl(gwas, qtl, drop_ambiguous): every QTL row of every (dataset, gene) unit against the GWAS
#
# Mode "alleles" (GWAS has chr, pos, ea, oa; QTL has chr, pos, ref, alt): joined on chr:pos, then
#   same          QTL alt = GWAS effect allele, ref = other              beta kept
#   flipped       alleles swapped                                        QTL beta sign flipped
#   strand_flipped / strand_flipped_flipped: the same on the opposite strand (complemented alleles)
#   ambiguous_kept / ambiguous_kept_flipped: A/T or C/G: the strand cannot be checked; taken as the
#                 same strand (both tables on the forward strand of one build), unless drop_ambiguous
#   ambiguous_dropped (only with drop_ambiguous), allele_mismatch (different alleles at that position:
#                 another variant), not_in_gwas, missing_effect (beta or se missing / se <= 0)
#   duplicate_dropped: a QTL row matching two GWAS rows, or two QTL rows of one unit matching one GWAS
#                 variant: all copies dropped (coloc refuses repeated SNP names)
# Mode "id" (alleles or positions missing on either side): joined on the GWAS ID = QTL variant_id, and the
#   alleles are NOT checked (status id_only). coloc.abf does not use the beta sign; coloc.susie with LD
#   does, so run_colocalization.R refuses an LD run in this mode. SMR's p and HyPrColoc without LD do not
#   use the sign either; SMR's beta direction does, and those rows say alleles_checked = FALSE.
#
# Returns list(mode, matched = one row per kept (dataset, gene, snp), counts = one row per unit)
# ---------------------------------------------------------------------------
MATCH_STATUSES <- c("same", "flipped", "strand_flipped", "strand_flipped_flipped", "ambiguous_kept", "ambiguous_kept_flipped",
                    "id_only", "ambiguous_dropped", "allele_mismatch", "not_in_gwas", "missing_effect", "duplicate_dropped")
KEPT_STATUSES <- MATCH_STATUSES[1:7]
FLIP_STATUSES <- c("flipped", "strand_flipped_flipped", "ambiguous_kept_flipped")

match_gwas_qtl <- function(gwas, qtl, drop_ambiguous = FALSE) {
    q <- copy(qtl)[, qrow := .I]
    n_unit <- q[, .(n_qtl_variants = .N), by = .(dataset, gene)]
    q[, ok_eff := is.finite(as.numeric(beta)) & is.finite(as.numeric(se)) & as.numeric(se) > 0]
    st_missing <- q[ok_eff == FALSE, .(qrow, dataset, gene, status = "missing_effect")]
    q <- q[ok_eff == TRUE]
    g <- gwas[is.finite(as.numeric(beta)) & is.finite(as.numeric(se)) & as.numeric(se) > 0]
    gmaf <- if ("maf" %in% names(g)) as.numeric(g$maf) else NA_real_
    qmaf <- if ("maf" %in% names(q)) as.numeric(q$maf) else NA_real_
    qp <- if ("pvalue" %in% names(q)) as.numeric(q$pvalue) else NA_real_
    qn <- if ("n" %in% names(q)) as.numeric(q$n) else NA_real_
    mode <- if (all(c("chr", "pos", "ea", "oa") %in% names(g)) && all(c("chr", "pos", "ref", "alt") %in% names(q))) "alleles" else "id"
    q2 <- q[, .(qrow, dataset, gene, variant_id, beta_qtl = as.numeric(beta), se_qtl = as.numeric(se), pvalue_qtl = qp, maf_qtl = qmaf, n_qtl = qn)]
    g2 <- g[, .(snp = as.character(snp), beta_gwas = as.numeric(beta), se_gwas = as.numeric(se), maf_gwas = gmaf)]
    if (mode == "alleles") {
        q2[, `:=`(chr = norm_chr(q$chr), pos = as.integer(q$pos), ref = toupper(q$ref), alt = toupper(q$alt))]
        g2[, `:=`(chr = norm_chr(g$chr), pos = as.integer(g$pos), ea = toupper(g$ea), oa = toupper(g$oa))]
        m <- merge(q2, g2, by = c("chr", "pos"), allow.cartesian = TRUE)
        amb   <- is_ambiguous(m$ref, m$alt)
        same  <- m$alt == m$ea & m$ref == m$oa
        swap  <- m$alt == m$oa & m$ref == m$ea
        csame <- complement_allele(m$alt) == m$ea & complement_allele(m$ref) == m$oa
        cswap <- complement_allele(m$alt) == m$oa & complement_allele(m$ref) == m$ea
        same[is.na(same)] <- FALSE; swap[is.na(swap)] <- FALSE; csame[is.na(csame)] <- FALSE; cswap[is.na(cswap)] <- FALSE
        m[, status := fcase(amb & (same | swap) & drop_ambiguous, "ambiguous_dropped",
                            amb & same, "ambiguous_kept", amb & swap, "ambiguous_kept_flipped",
                            same, "same", swap, "flipped", csame, "strand_flipped", cswap, "strand_flipped_flipped",
                            default = "allele_mismatch")]
    } else {
        m <- merge(q2, g2, by.x = "variant_id", by.y = "snp", allow.cartesian = TRUE)
        m[, snp := variant_id]
        m[, status := "id_only"]
    }
    m[status %in% FLIP_STATUSES, beta_qtl := -beta_qtl]
    m[, kept := status %in% KEPT_STATUSES]
    # per QTL row: one compatible GWAS row -> kept; several -> duplicate; none -> why
    m[, n_kept_row := sum(kept), by = qrow]
    per_row <- if (nrow(m) == 0) data.table(qrow = integer(), dataset = character(), gene = character(), status = character()) else
               m[, .(status = if (n_kept_row[1] > 1L) "duplicate_dropped" else if (n_kept_row[1] == 1L) status[kept][1]
                     else if (any(status == "ambiguous_dropped")) "ambiguous_dropped" else "allele_mismatch"),
                 by = .(qrow, dataset, gene)]
    matched <- m[kept == TRUE & n_kept_row == 1L]
    # two QTL rows of one unit on one GWAS variant: drop all copies
    matched[, n_same_snp := .N, by = .(dataset, gene, snp)]
    dup_rows <- matched[n_same_snp > 1L, qrow]
    per_row[qrow %in% dup_rows, status := "duplicate_dropped"]
    matched <- matched[n_same_snp == 1L]
    not_in <- q2[!qrow %in% m$qrow, .(qrow, dataset, gene, status = "not_in_gwas")]
    st_all <- rbindlist(list(st_missing, per_row, not_in), use.names = TRUE)
    # each side keeps its own MAF: coloc's sdY for a quantitative GWAS comes from the GWAS's own frequencies
    # (ea / oa, the GWAS's effect and other allele, kept so that ld_for_unit() can orient the LD matrix to them)
    keep_cols <- intersect(c("dataset", "gene", "variant_id", "snp", "chr", "pos", "ea", "oa", "beta_gwas", "se_gwas", "beta_qtl", "se_qtl",
                             "pvalue_qtl", "maf_gwas", "maf_qtl", "n_qtl", "status"), names(matched))
    matched <- matched[, ..keep_cols]
    setnames(matched, "status", "match_status")
    # counts per unit, every status a column (0 when none)
    cnt <- if (nrow(st_all)) dcast(st_all[, .N, by = .(dataset, gene, status)], dataset + gene ~ status, value.var = "N", fill = 0L)
           else data.table(dataset = character(), gene = character())
    for (s in MATCH_STATUSES) if (!s %in% names(cnt)) cnt[, (s) := 0L]
    setnames(cnt, MATCH_STATUSES, paste0("n_", MATCH_STATUSES))
    cnt <- merge(n_unit, cnt, by = c("dataset", "gene"), all.x = TRUE)
    for (s in paste0("n_", MATCH_STATUSES)) set(cnt, which(is.na(cnt[[s]])), s, 0L)
    kept_n <- matched[, .(n_shared = .N), by = .(dataset, gene)]
    cnt <- merge(cnt, kept_n, by = c("dataset", "gene"), all.x = TRUE)
    cnt[is.na(n_shared), n_shared := 0L]
    cnt[, n_beta_sign_flipped := n_flipped + n_strand_flipped_flipped + n_ambiguous_kept_flipped]
    cnt[, match_mode := mode]
    setcolorder(cnt, c("dataset", "gene", "match_mode", "n_qtl_variants", "n_shared", "n_beta_sign_flipped"))
    list(mode = mode, matched = matched, counts = cnt[])
}

# ---------------------------------------------------------------------------
# match_duplicates(counts): the units with QTL rows dropped as duplicates, as "dataset gene (n)" strings.
# Two QTL rows of one unit on one variant mean the unit mixes two things (two ancestries or tissues under
# one label, or a repeated row): run_colocalization.R prints them in a WARNING rather than only a count.
# ---------------------------------------------------------------------------
match_duplicates <- function(counts) {
    d <- counts[n_duplicate_dropped > 0L]
    if (nrow(d) == 0) return(character())
    sprintf("%s %s (%d)", d$dataset, d$gene, as.integer(d$n_duplicate_dropped))
}

# ---------------------------------------------------------------------------
# LD for coloc.susie (9 Dec 2026 review). The 30 Nov code looked the GWAS SNP IDs up in rownames(LD), but
# bin/calculate_cohort_ld.R wrote the matrix with no dimnames, its `snps` being SeqArray variant.id
# (integer indices) and its values r^2: no gene ever had an SNP in common, and every gene fell back to
# coloc.abf with nothing but the method string saying so.
#
# ld_prepare(obj, file) -> list(mode, M, chr, pos, ref, alt):
#   mode "alleles": an RDS from calculate_cohort_ld.R --format coloc (9 Dec 2026 on): list(LD, chr, pos,
#     ref, alt, value = "r"). LD is the SIGNED correlation of the ref/alt dosages; it is matched to the
#     GWAS by chr:pos and alleles, and oriented to the GWAS effect allele (ld_for_unit).
#   mode "id": a plain matrix with variant names as dimnames (any other source). Matched on the GWAS SNP
#     ID; the allele each row counts is unknown, so the caller says the LD orientation is not checked.
#   Anything else stops, naming what is missing and how to remake it: an RDS without positions / alleles
#   (calculate_cohort_ld.R before 9 Dec 2026, whose `snps` are SeqArray indices) or one holding r^2.
# ---------------------------------------------------------------------------
ld_prepare <- function(obj, file = "LD file") {
    remake <- "remake it with bin/calculate_cohort_ld.R --format coloc (9 Dec 2026 or later: signed r, with chr / pos / ref / alt)"
    if (is.matrix(obj) || inherits(obj, "Matrix")) {
        M <- as.matrix(obj)
        if (is.null(rownames(M)) || is.null(colnames(M)))
            stop(file, ": an LD matrix without variant names (dimnames); coloc.susie cannot tell which row is which variant: ", remake, call. = FALSE)
        return(list(mode = "id", M = M))
    }
    if (!is.list(obj)) stop(file, ": not an LD matrix or a list holding one (", class(obj)[1], "); ", remake, call. = FALSE)
    M <- if (!is.null(obj$LD)) obj$LD else obj$ld_matrix
    if (is.null(M)) stop(file, ": the list has no LD (or ld_matrix) element; it has: ", paste(names(obj), collapse = ", "), call. = FALSE)
    M <- as.matrix(M)
    v <- if (!is.null(obj$variants)) obj$variants else obj
    have <- vapply(c("chr", "pos", "ref", "alt"), function(k) !is.null(v[[k]]) && length(v[[k]]) == nrow(M), logical(1))
    if (all(have)) {
        if (!identical(obj$value, "r"))
            stop(file, ": holds r^2 (no value = \"r\" element: calculate_cohort_ld.R before 9 Dec 2026), and coloc.susie needs the signed correlation r; ", remake, call. = FALSE)
        return(list(mode = "alleles", M = M, chr = norm_chr(v$chr), pos = as.integer(v$pos), ref = toupper(as.character(v$ref)), alt = toupper(as.character(v$alt))))
    }
    if (!is.null(rownames(M)) && !is.null(colnames(M))) return(list(mode = "id", M = M))
    stop(file, ": the LD matrix has neither variant names nor ", paste(c("chr", "pos", "ref", "alt")[!have], collapse = " / "),
         " for its rows", if (!is.null(obj$snps)) " (its `snps` are SeqArray variant.id indices, which no GWAS ID matches)" else "", "; ", remake, call. = FALSE)
}

# ld_for_unit(mg, ld) -> list(keep = rows of mg that have LD, LD = matrix over mg$snp[keep] (dimnames = those
# SNP names), n_flipped = LD rows whose sign was flipped). In "alleles" mode a row of mg (the GWAS's chr, pos,
# ea, oa) takes the LD variant at that position with the same alleles: alt = ea -> as is; alt = oa -> its row
# and column change sign (the correlation of the other allele's dosage); the same on the opposite strand.
# A row matching no LD variant, or two, is left out.
ld_for_unit <- function(mg, ld) {
    if (ld$mode == "id") {
        keep <- which(mg$snp %in% rownames(ld$M))
        s <- mg$snp[keep]
        L <- ld$M[s, s, drop = FALSE]
        return(list(keep = keep, LD = L, n_flipped = 0L))
    }
    if (!all(c("chr", "pos", "ea", "oa") %in% names(mg)))
        stop("LD with positions and alleles needs the matched variants' chr / pos / ea / oa (the GWAS has no alleles)", call. = FALSE)
    a <- data.table(i = seq_len(nrow(mg)), chr = norm_chr(mg$chr), pos = as.integer(mg$pos), ea = toupper(mg$ea), oa = toupper(mg$oa))
    b <- data.table(k = seq_along(ld$pos), chr = ld$chr, pos = ld$pos, ref = ld$ref, alt = ld$alt)
    m <- merge(a, b, by = c("chr", "pos"), allow.cartesian = TRUE)
    if (nrow(m)) {
        m[, sgn := fcase(alt == ea & ref == oa, 1, alt == oa & ref == ea, -1,
                         complement_allele(alt) == ea & complement_allele(ref) == oa, 1,
                         complement_allele(alt) == oa & complement_allele(ref) == ea, -1, default = NA_real_)]
        m <- m[!is.na(sgn)]
        m <- m[m[, .(r = .I[.N == 1L]), by = i]$r]     # a row matching two LD variants: left out
    } else m[, sgn := numeric()]
    setorder(m, i)
    L <- ld$M[m$k, m$k, drop = FALSE] * outer(as.numeric(m$sgn), as.numeric(m$sgn))
    dimnames(L) <- list(mg$snp[m$i], mg$snp[m$i])
    list(keep = m$i, LD = L, n_flipped = sum(m$sgn < 0))
}

# ---------------------------------------------------------------------------
# coloc_extract(res): coloc's native output as tables.
#   coloc.abf:   res$summary is a named vector (nsnps, PP.H0.abf .. PP.H4.abf); res$results has SNP.PP.H4
#   coloc.susie: res$summary is a data.table, one row per credible-set pair (nsnps, hit1, hit2,
#                PP.H0.abf .. PP.H4.abf, idx1, idx2); res$results has SNP.PP.H4.row<k> per pair k
# Returns list(pairs = every summary row with cs_row, snp = per-SNP SNP.PP.H4 in long form with cs_row),
# or NULL when the summary holds no result (coloc.susie found no credible set)
# ---------------------------------------------------------------------------
PP_COLS <- paste0("PP.H", 0:4, ".abf")
coloc_extract <- function(res) {
    s <- res$summary
    if (is.null(s) || length(s) == 0) return(NULL)
    if (is.data.frame(s)) {
        pairs <- as.data.table(s)
        if (nrow(pairs) == 0 || !all(PP_COLS %in% names(pairs)) || all(is.na(pairs$PP.H4.abf))) return(NULL)
    } else {
        if (!all(PP_COLS %in% names(s))) return(NULL)
        pairs <- as.data.table(as.list(s))
    }
    pairs[, cs_row := seq_len(.N)]
    snp <- data.table(cs_row = integer(), snp = character(), SNP.PP.H4 = numeric())
    r <- res$results
    if (!is.null(r) && "snp" %in% names(r)) {
        r <- as.data.table(r)
        rowcols <- grep("^SNP\\.PP\\.H4\\.row[0-9]+$", names(r), value = TRUE)
        if (length(rowcols)) {
            snp <- melt(r[, c("snp", rowcols), with = FALSE], id.vars = "snp", variable.name = "col", value.name = "SNP.PP.H4")
            snp[, cs_row := as.integer(sub("^SNP\\.PP\\.H4\\.row", "", col))][, col := NULL]
            snp[, snp := as.character(snp)]
            setcolorder(snp, c("cs_row", "snp", "SNP.PP.H4"))
        } else if ("SNP.PP.H4" %in% names(r)) {
            snp <- r[, .(cs_row = 1L, snp = as.character(snp), SNP.PP.H4 = as.numeric(SNP.PP.H4))]
        }
    }
    list(pairs = pairs, snp = snp)
}
