#!/usr/bin/env Rscript
# Unit checks for bin/coloc_match.R (needs only data.table). Prints "ok <what>" or "FAIL <what>" per
# check and exits 1 if any failed. Run by tests/test_chassis.sh:  Rscript tests/test_coloc_match.R <repo>
args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) > 0) args[1] else "."
source(file.path(repo, "bin", "coloc_match.R"))

failed <- 0L
check <- function(what, cond) {
    if (isTRUE(cond)) cat("ok  ", what, "\n") else { cat("FAIL", what, "\n"); failed <<- failed + 1L }
}
err_of <- function(expr) tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))

# --- QTL gene column: gene_id (PREPARE_QTL_DATA before 9 Dec), phenotype_id (tensorQTL) -> gene -------
q <- qtl_standardize(data.table(variant_id = "v1", gene_id = "ENSG1", beta = 1, se = 1), default_dataset = "eqtl")
check("gene_id is read as gene", identical(q$gene, "ENSG1") && !"gene_id" %in% names(q))
q <- qtl_standardize(data.table(variant_id = "v1", phenotype_id = "ENSG2", slope = 1, slope_se = 1), default_dataset = "eqtl")
check("phenotype_id / slope / slope_se are read as gene / beta / se", identical(q$gene, "ENSG2") && q$beta == 1 && q$se == 1)
e <- err_of(qtl_standardize(data.table(variant_id = "v1", beta = 1, se = 1), default_dataset = "eqtl", file = "x.tsv"))
check("a QTL table without a gene column: refused, naming what it has", grepl("x.tsv has no gene column", e) && grepl("it has: variant_id, beta, se", e))
q <- qtl_standardize(data.table(variant_id = "v1", gene = "G", beta = 1, se = 1, source = "GTEx", tissue = "Whole_Blood"), default_dataset = "eqtl")
check("dataset label from source, with the tissue: GTEx/Whole_Blood", identical(q$dataset, "GTEx/Whole_Blood"))
q <- qtl_standardize(data.table(variant_id = "v1", gene = "G", beta = 1, se = 1), default_dataset = "eqtl")
check("no dataset column: labelled with the default", identical(q$dataset, "eqtl"))

# --- GWAS columns ----------------------------------------------------------------------------------
g <- gwas_standardize(data.table(CHR = "chr1", POS = 100L, ID = "rs1", REF = "A", ALT = "G", BETA = 0.1, SE = 0.01, P = 1e-3))
check("pipeline sumstats (CHR POS ID REF ALT BETA SE P): ea = ALT, oa = REF", g$ea == "G" && g$oa == "A" && g$snp == "rs1")
g <- gwas_standardize(data.table(CHR = 1, POS = 100L, ID = "rs1", REF = "A", ALT = "G", A1 = "A", BETA = 0.1, SE = 0.01))
check("plink2 (REF ALT A1, A1 = REF): ea = A1 = A, oa = G", g$ea == "A" && g$oa == "G")

# --- allele matching -------------------------------------------------------------------------------
gw <- gwas_standardize(data.table(
    CHR = 1, POS = c(100L, 200L, 300L, 400L, 500L, 600L, 700L, 800L),
    ID  = paste0("rs", 1:8),
    REF = c("A", "A", "A", "A", "C", "A", "A", "A"),
    ALT = c("G", "G", "G", "T", "G", "G", "C", "G"),
    BETA = 0.2, SE = 0.05, MAF = 0.3))
qt <- qtl_standardize(data.table(
    chr = 1, pos = c(100L, 200L, 300L, 400L, 500L, 600L, 700L, 900L, 800L),
    ref = c("A", "G", "T", "A", "C", "A", "G", "A", "A"),
    alt = c("G", "A", "C", "T", "G", "C", "T", "G", "G"),
    gene = "G1", beta = c(0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, NA), se = 0.1, pvalue = 1e-5, maf = 0.3), default_dataset = "eqtl")
# rows: 100 same; 200 swapped; 300 strand (T/C = complement of A/G) same; 400 A/T ambiguous same;
# 500 C/G ambiguous same; 600 A/C vs A/G mismatch; 700 G/T = complement of C/A, GWAS A/C swapped -> strand+flip;
# 900 not in GWAS; 800 beta missing
mt <- match_gwas_qtl(gw, qt)
m <- mt$matched[order(pos)]
check("allele mode used when both sides have chr, pos and alleles", mt$mode == "alleles")
check("same alleles: beta kept", m[pos == 100, beta_qtl] == 0.5 && m[pos == 100, match_status] == "same")
check("swapped alleles: QTL beta sign flipped", m[pos == 200, beta_qtl] == -0.5 && m[pos == 200, match_status] == "flipped")
check("opposite strand: kept, sign kept", m[pos == 300, beta_qtl] == 0.5 && m[pos == 300, match_status] == "strand_flipped")
check("opposite strand and swapped: sign flipped", m[pos == 700, beta_qtl] == -0.5 && m[pos == 700, match_status] == "strand_flipped_flipped")
check("A/T and C/G: kept by default (status ambiguous_kept)", all(m[pos %in% c(400, 500), match_status] == "ambiguous_kept"))
check("another variant at the same position (A/C vs A/G): not matched", !600 %in% m$pos)
check("the GWAS ID is the SNP name coloc gets", identical(m[pos == 100, snp], "rs1"))
cn <- mt$counts
check("counts per gene: 9 QTL rows, 6 shared, 2 sign flips, 1 not in GWAS, 1 mismatch, 1 missing effect, 2 ambiguous kept",
      cn$n_qtl_variants == 9 && cn$n_shared == 6 && cn$n_beta_sign_flipped == 2 && cn$n_not_in_gwas == 1 &&
      cn$n_allele_mismatch == 1 && cn$n_missing_effect == 1 && cn$n_ambiguous_kept == 2)
check("counts add up: every QTL row has one status",
      cn$n_qtl_variants == sum(unlist(cn[, paste0("n_", MATCH_STATUSES), with = FALSE])))
mt2 <- match_gwas_qtl(gw, qt, drop_ambiguous = TRUE)
check("--drop_ambiguous: A/T and C/G dropped and counted", mt2$counts$n_ambiguous_dropped == 2 && mt2$counts$n_shared == 4 &&
      !any(c(400, 500) %in% mt2$matched$pos))

# duplicates: two QTL rows of one gene at one variant -> both dropped; the same rows in two datasets -> both kept
qd <- qtl_standardize(data.table(chr = 1, pos = c(100L, 100L, 200L, 100L), ref = "A", alt = "G", gene = "G1", beta = 0.5, se = 0.1,
                                 dataset = c("S1", "S1", "S1", "S2")), default_dataset = "eqtl")
md <- match_gwas_qtl(gw, qd)
check("two rows of one dataset+gene at one variant: both dropped, counted", md$counts[dataset == "S1", n_duplicate_dropped] == 2 &&
      !any(md$matched[dataset == "S1", pos] == 100))
check("datasets are not pooled: S2's row at 100 is its own unit, kept", md$counts[dataset == "S2", n_shared] == 1 &&
      nrow(md$counts) == 2)

# id mode: no alleles on the GWAS side
gid <- gwas_standardize(data.table(SNP = c("v1", "v2"), BETA = 0.1, SE = 0.05))
qid <- qtl_standardize(data.table(variant_id = c("v1", "v2", "v3"), gene = "G1", beta = 0.2, se = 0.05), default_dataset = "eqtl")
mi <- match_gwas_qtl(gid, qid)
check("no alleles on one side: id mode, status id_only, counts", mi$mode == "id" && all(mi$matched$match_status == "id_only") &&
      mi$counts$n_shared == 2 && mi$counts$n_not_in_gwas == 1)

# --- review 9 Dec 2026: ancestry strata of one source and tissue are separate units -----------------
qa <- qtl_standardize(data.table(chr = 1, pos = rep(seq(1000L, 12000L, 1000L), 2), ref = "A", alt = "G", gene = "G1", beta = 0.3, se = 0.05,
                                 source = "mesa_eqtl", tissue = "monocyte", ancestry = rep(c("AFR", "EUR"), each = 12)), default_dataset = "eqtl")
check("ancestry in the dataset label: mesa_eqtl/monocyte/AFR and .../EUR", identical(sort(unique(qa$dataset)), c("mesa_eqtl/monocyte/AFR", "mesa_eqtl/monocyte/EUR")))
ga <- gwas_standardize(data.table(CHR = 1, POS = seq(1000L, 12000L, 1000L), ID = paste0("rs", 1:12), REF = "A", ALT = "G", BETA = 0.1, SE = 0.05))
ma <- match_gwas_qtl(ga, qa)
check("two ancestries of one source+tissue: two units of 12 shared, none duplicate_dropped",
      nrow(ma$counts) == 2 && all(ma$counts$n_qtl_variants == 12) && all(ma$counts$n_shared == 12) && all(ma$counts$n_duplicate_dropped == 0))
qa2 <- qtl_standardize(data.table(variant_id = "v1", gene = "G", beta = 1, se = 1, dataset = "mesa_AFR", ancestry = "AFR"), default_dataset = "eqtl")
check("ancestry already in the label (PREPARE_QTL_DATA name mesa_AFR): not repeated", identical(qa2$dataset, "mesa_AFR"))
qa3 <- qtl_standardize(data.table(variant_id = "v1", gene = "G", beta = 1, se = 1, source = "GTEx", ancestry = NA_character_), default_dataset = "eqtl")
check("ancestry NA: label unchanged", identical(qa3$dataset, "GTEx"))

# --- review 9 Dec 2026: each engine's native header (subworkflows/gwas/main.nf) ----------------------
qsw <- qtl_standardize(data.table(chr = 1, pos = c(100L, 200L, 300L), ref = "G", alt = "A", gene = "G1", beta = 0.3, se = 0.05, maf = 0.4),
                       default_dataset = "eqtl")
# REGENIE: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA (ALLELE1 = effect)
rg <- gwas_standardize(data.table(CHROM = 1, GENPOS = c(100L, 200L, 300L), ID = paste0("rs", 1:3), ALLELE0 = "A", ALLELE1 = "G",
                                  A1FREQ = 0.8, INFO = 1, N = 500, TEST = "ADD", BETA = 0.1, SE = 0.02, CHISQ = 25, LOG10P = 6, EXTRA = NA))
check("REGENIE: GENPOS is the position, ALLELE1 the effect allele, A1FREQ the MAF (0.8 -> 0.2)",
      all(rg$pos == c(100, 200, 300)) && all(rg$ea == "G") && all(rg$oa == "A") && all(abs(rg$maf - 0.2) < 1e-12))
mr <- match_gwas_qtl(rg, qsw)
check("REGENIE vs a QTL with swapped alleles: allele mode, beta_qtl flipped to -0.3 (was id mode, +0.3)",
      mr$mode == "alleles" && all(mr$matched$beta_qtl == -0.3) && all(mr$matched$match_status == "flipped"))
check("matched rows keep each side's MAF (maf_gwas 0.2, maf_qtl 0.4), no shared maf column",
      all(abs(mr$matched$maf_gwas - 0.2) < 1e-12) && all(abs(mr$matched$maf_qtl - 0.4) < 1e-12) && !"maf" %in% names(mr$matched))
# SAIGE: CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 MissingRate BETA SE Tstat var p.value (BETA for Allele2)
sg <- gwas_standardize(data.table(CHR = 1, POS = c(100L, 200L, 300L), MarkerID = paste0("1:", 1:3), Allele1 = "G", Allele2 = "A",
                                  AC_Allele2 = 10, AF_Allele2 = 0.1, MissingRate = 0, BETA = 0.1, SE = 0.02, Tstat = 1, var = 1, p.value = 1e-6))
check("SAIGE: MarkerID is the SNP, Allele2 the effect allele, Allele1 the other, AF_Allele2 the MAF",
      all(sg$snp == paste0("1:", 1:3)) && all(sg$ea == "A") && all(sg$oa == "G") && all(abs(sg$maf - 0.1) < 1e-12) && all(sg$pval == 1e-6))
ms <- match_gwas_qtl(sg, qsw)
check("SAIGE vs QTL ref G alt A: allele mode, same, beta kept", ms$mode == "alleles" && all(ms$matched$match_status == "same") && all(ms$matched$beta_qtl == 0.3))
# BOLT-LMM: SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ F_MISS BETA SE P_BOLT_LMM_INF P_BOLT_LMM (GENPOS = cM)
bl <- gwas_standardize(data.table(SNP = paste0("rs", 1:3), CHR = 1, BP = c(100L, 200L, 300L), GENPOS = 0.5, ALLELE1 = "A", ALLELE0 = "G",
                                  A1FREQ = 0.3, F_MISS = 0, BETA = 0.1, SE = 0.02, P_BOLT_LMM_INF = 1e-5, P_BOLT_LMM = 1e-6))
check("BOLT-LMM: BP is the position (not GENPOS, cM), ALLELE1 the effect allele, P_BOLT_LMM the P",
      all(bl$pos == c(100, 200, 300)) && all(bl$ea == "A") && all(bl$oa == "G") && all(bl$pval == 1e-6))
check("BOLT-LMM vs QTL ref G alt A: allele mode, same", match_gwas_qtl(bl, qsw)$mode == "alleles" && all(match_gwas_qtl(bl, qsw)$matched$match_status == "same"))
# plink2 linear: #CHROM POS ID REF ALT PROVISIONAL_REF? A1 OMITTED A1_FREQ TEST OBS_CT BETA SE T_STAT P ERRCODE
p2 <- gwas_standardize(data.table(`#CHROM` = 1, POS = c(100L, 200L, 300L), ID = paste0("rs", 1:3), REF = "G", ALT = "A", `PROVISIONAL_REF?` = "N",
                                  A1 = "G", OMITTED = "A", A1_FREQ = 0.7, TEST = "ADD", OBS_CT = 500, BETA = 0.1, SE = 0.02, T_STAT = 5, P = 1e-6, ERRCODE = "."))
check("plink2 linear: #CHROM / POS, A1 = G the effect allele (here REF), A1_FREQ 0.7 -> MAF 0.3",
      all(p2$chr == 1) && all(p2$ea == "G") && all(p2$oa == "A") && all(abs(p2$maf - 0.3) < 1e-12))
check("plink2 (A1 = REF G) vs QTL alt A: flipped", all(match_gwas_qtl(p2, qsw)$matched$match_status == "flipped"))
# plink2 logistic (PLINK2_GWAS for a binary trait, no 'beta' modifier): OR and LOG(OR)_SE
p2l <- gwas_standardize(data.table(`#CHROM` = 1, POS = 100L, ID = "rs1", REF = "G", ALT = "A", A1 = "A", A1_FREQ = 0.2, TEST = "ADD",
                                   OBS_CT = 500, OR = 2, `LOG(OR)_SE` = 0.1, Z_STAT = 6.9, P = 1e-6))
check("plink2 logistic: beta = log(OR), se = LOG(OR)_SE", abs(p2l$beta - log(2)) < 1e-12 && p2l$se == 0.1)

# --- coloc_extract: both result shapes -------------------------------------------------------------
abf <- list(summary = c(nsnps = 3, PP.H0.abf = 0.1, PP.H1.abf = 0.1, PP.H2.abf = 0.1, PP.H3.abf = 0.1, PP.H4.abf = 0.6),
            results = data.frame(snp = c("a", "b", "c"), V.df1 = 1, SNP.PP.H4 = c(0.7, 0.2, 0.1)))
ex <- coloc_extract(abf)
check("coloc.abf (named vector summary): one pair row, PP4 0.6; 3 per-SNP rows", nrow(ex$pairs) == 1 && ex$pairs$PP.H4.abf == 0.6 &&
      nrow(ex$snp) == 3 && ex$snp[snp == "a", SNP.PP.H4] == 0.7)
sus <- list(summary = data.table(nsnps = 3, hit1 = c("a", "b"), hit2 = c("a", "c"), PP.H0.abf = 0, PP.H1.abf = 0, PP.H2.abf = 0,
                                 PP.H3.abf = c(0.1, 0.8), PP.H4.abf = c(0.9, 0.2), idx1 = 1:2, idx2 = 1:2),
            results = data.table(snp = c("a", "b", "c"), SNP.PP.H4.row1 = c(0.8, 0.1, 0.1), SNP.PP.H4.row2 = c(0.1, 0.1, 0.8)))
e <- err_of(sus$summary["PP.H4.abf"])
check("(the 30 Nov extraction res$summary[\"PP.H4.abf\"] does fail on a coloc.susie data.table)", nzchar(e))
ex <- coloc_extract(sus)
check("coloc.susie (data.table summary): both credible-set pairs kept, hit1/hit2 kept", nrow(ex$pairs) == 2 && identical(ex$pairs$hit1, c("a", "b")))
check("coloc.susie per-SNP: SNP.PP.H4.row<k> in long form with cs_row", nrow(ex$snp) == 6 && ex$snp[cs_row == 2 & snp == "c", SNP.PP.H4] == 0.8)
check("coloc.susie with no credible set (summary NULL): NULL, so the caller falls back", is.null(coloc_extract(list(summary = NULL))))

# --- review 2, 9 Dec 2026 ---------------------------------------------------------------------------
# GWAS columns literally named chr / pos (lower case), and columns named e / o (data.table scoping)
for (d in list(data.table(SNP = "rs1", chr = "1", pos = 100L, A1 = "G", A2 = "A", BETA = 0.1, SE = 0.01),
               data.table(SNP = "rs1", CHR = "1", pos = 100L, EA = "G", OA = "A", BETA = 0.1, SE = 0.01),
               data.table(SNP = "rs1", chr = "chr1", POS = 100L, EA = "G", OA = "A", BETA = 0.1, SE = 0.01))) {
    g <- tryCatch(gwas_standardize(d), error = function(e) NULL)
    check(paste0("GWAS with columns ", paste(names(d)[2:5], collapse = " "), ": read (chr 1, pos 100, ea G, oa A)"),
          !is.null(g) && norm_chr(g$chr) == "1" && g$pos == 100L && g$ea == "G" && g$oa == "A")
}
g <- tryCatch(gwas_standardize(data.table(SNP = "rs1", CHR = 1, POS = 100L, EA = "G", OA = "A", BETA = 0.1, SE = 0.01, e = "x", o = "y")), error = function(e) conditionMessage(e))
check("GWAS with extra columns named e and o: ea / oa still from EA / OA (get(e) inside j read the column `e`)",
      is.data.table(g) && g$ea == "G" && g$oa == "A")

# matched rows carry the GWAS alleles (ld_for_unit orients LD to them); duplicates are listed by unit
gw <- gwas_standardize(data.table(CHR = 1, POS = c(100L, 200L), ID = c("rs1", "rs2"), REF = "A", ALT = "G", BETA = 0.1, SE = 0.01))
qd <- qtl_standardize(data.table(chr = 1, pos = c(100L, 100L, 200L), ref = "A", alt = "G", gene = "G1", beta = 0.2, se = 0.05, dataset = "S"), default_dataset = "eqtl")
mt <- match_gwas_qtl(gw, qd)
check("matched table keeps ea / oa", all(c("ea", "oa") %in% names(mt$matched)))
check("match_duplicates names the unit with two QTL rows on one variant: 'S G1 (2)'", identical(match_duplicates(mt$counts), "S G1 (2)"))

# LD: what calculate_cohort_ld.R wrote before 9 Dec (no dimnames, snps = SeqArray indices, r^2) is refused
M <- matrix(c(1, 0.25, 0.25, 1), 2)
e <- err_of(ld_prepare(list(LD = M, snps = 1:2, pos = c(100L, 200L), n = 50), "old.ld.rds"))
check("old cohort LD RDS (no names, no alleles, SeqArray indices): refused, naming the remake", grepl("old.ld.rds: the LD matrix has neither variant names nor chr / ref / alt", e) &&
      grepl("SeqArray variant.id indices", e) && grepl("calculate_cohort_ld.R --format coloc", e))
e <- err_of(ld_prepare(M, "bare.rds"))
check("a bare matrix without dimnames: refused", grepl("without variant names", e))
e <- err_of(ld_prepare(list(LD = M, chr = c("1", "1"), pos = c(100L, 200L), ref = c("A", "A"), alt = c("G", "G")), "r2.rds"))
check("positions and alleles but no value = \"r\": refused as r^2", grepl("holds r\\^2", e))
idm <- M; dimnames(idm) <- list(c("rs1", "rs2"), c("rs1", "rs2"))
check("a named matrix: mode id", identical(ld_prepare(idm)$mode, "id"))
# new format: 3 LD variants; 200 has its alleles the other way round (ref G, alt A); 300 is not in the GWAS
R <- matrix(c(1, 0.5, 0.1, 0.5, 1, 0.2, 0.1, 0.2, 1), 3)
ld <- ld_prepare(list(LD = R, value = "r", chr = c("chr1", "1", "1"), pos = c(100L, 200L, 300L), ref = c("A", "G", "C"), alt = c("G", "A", "T")))
check("cohort LD RDS (9 Dec on): mode alleles", identical(ld$mode, "alleles"))
mg <- data.table(snp = c("rs1", "rs2", "rs9"), chr = "1", pos = c(100L, 200L, 900L), ea = "G", oa = "A")
lu <- ld_for_unit(mg, ld)
check("ld_for_unit: rs1 and rs2 in the LD (matched by chr:pos and alleles, not by ID); rs9 left out", identical(lu$keep, 1:2) && identical(rownames(lu$LD), c("rs1", "rs2")))
check("ld_for_unit: rs2's LD alleles are the GWAS's swapped -> r(rs1, rs2) = -0.5, diagonal 1", isTRUE(all.equal(lu$LD["rs1", "rs2"], -0.5)) && all(diag(lu$LD) == 1) && lu$n_flipped == 1L)
lu2 <- ld_for_unit(data.table(snp = "x", chr = "1", pos = 100L, ea = "A", oa = "C"), ld)
check("ld_for_unit: different alleles at the position -> not matched", length(lu2$keep) == 0L)
lu3 <- ld_for_unit(data.table(snp = c("a", "b"), chr = "1", pos = c(100L, 200L), ea = c("C", "C"), oa = c("T", "T")), ld)
check("ld_for_unit: the opposite strand matched (C/T for A/G at 100: as is; C/T for ref G alt A at 200: flipped) -> -0.5", identical(lu3$keep, 1:2) && isTRUE(all.equal(lu3$LD["a", "b"], -0.5)))

cat(if (failed == 0) "all coloc_match checks passed\n" else sprintf("%d coloc_match check(s) FAILED\n", failed))
quit(status = if (failed == 0) 0 else 1)
