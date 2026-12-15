#!/usr/bin/env Rscript
# FAKE SAIGE step 2 for tests/test_common_practice.sh (not SAIGE). Takes SAIGE 1.x's --key=value options and writes
# SAIGE's output layout (CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 MissingRate BETA SE Tstat var p.value
# p.value.NA Is.SPA) for the variants of --chrom in --bimFile (or --vcfFile, read with bcftools). The effects are
# made up but known: on ALT, BETA = 0.05 * ((POS / 10000) %% 7 - 3), SE 0.05; every third row is written with the
# alleles the other way round (Allele2 = REF, BETA negated), as a tool may; FAKE_SAIGE_HIT=<ID> gets BETA 0.8, p 1e-12;
# FAKE_SAIGE_BADALLELE=<ID> is written with alleles C/T, matching neither. Records its options in
# <SAIGEOutputFile>.fake_args.
a <- commandArgs(trailingOnly = TRUE)
o <- setNames(sub("^--[^=]+=", "", a), sub("=.*$", "", sub("^--", "", a)))
for (k in c("SAIGEOutputFile", "GMMATmodelFile", "varianceRatioFile", "chrom")) if (is.na(o[k])) stop("fake SAIGE step 2: --", k, " missing")
for (k in c("GMMATmodelFile", "varianceRatioFile")) if (!file.exists(o[k])) stop("fake SAIGE step 2: no ", o[k])
if (!is.na(o["vcfFile"])) {
    v <- read.delim(pipe(paste("bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n'", shQuote(o["vcfFile"]))), header = FALSE, colClasses = "character")
    b <- data.frame(chr = v$V1, id = v$V3, pos = as.integer(v$V2), ref = v$V4, alt = v$V5)
} else {
    if (is.na(o["bimFile"])) stop("fake SAIGE step 2: no --bimFile or --vcfFile")
    m <- read.delim(o["bimFile"], header = FALSE, colClasses = "character")
    b <- data.frame(chr = m$V1, id = m$V2, pos = as.integer(m$V4), ref = m$V6, alt = m$V5)
}
b <- b[b$chr == o["chrom"], ]
if (!nrow(b)) stop("fake SAIGE step 2: no variant on chrom ", o["chrom"])
beta <- 0.05 * ((b$pos / 10000) %% 7 - 3); se <- rep(0.05, nrow(b))
hit <- b$id == Sys.getenv("FAKE_SAIGE_HIT", "none"); beta[hit] <- 0.8
p <- 2 * pnorm(-abs(beta / se)); p[hit] <- 1e-12
swap <- seq_len(nrow(b)) %% 3 == 0
a1 <- ifelse(swap, b$alt, b$ref); a2 <- ifelse(swap, b$ref, b$alt); bb <- ifelse(swap, -beta, beta)
bad <- b$id == Sys.getenv("FAKE_SAIGE_BADALLELE", "none"); a1[bad] <- "C"; a2[bad] <- "T"
out <- data.frame(CHR = b$chr, POS = b$pos, MarkerID = b$id, Allele1 = a1, Allele2 = a2, AC_Allele2 = 10, AF_Allele2 = 0.1,
                  MissingRate = 0, BETA = bb, SE = se, Tstat = bb / se^2, var = 1 / se^2, p.value = p, p.value.NA = pmin(1, p * 1.5),
                  Is.SPA = "TRUE", check.names = FALSE)
write.table(out, o["SAIGEOutputFile"], sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(a, paste0(o["SAIGEOutputFile"], ".fake_args"))
cat("fake SAIGE step 2:", nrow(out), "variants on", o["chrom"], "\n")
