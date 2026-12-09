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

cat(if (failed == 0) "all coloc_match checks passed\n" else sprintf("%d coloc_match check(s) FAILED\n", failed))
quit(status = if (failed == 0) 0 else 1)
