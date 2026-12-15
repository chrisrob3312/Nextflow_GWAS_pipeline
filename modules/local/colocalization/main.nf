// Multi-Method Colocalization (thin wrappers around bin/run_colocalization.R)
// PARALLEL methods, each with its own multiple-testing handling:
//   coloc.susie per QTL type | HyPrColoc across ALL QTL types | OPERA on ALL QTLs
// One COLOC_RUN task per GWAS (stratum x trait, or meta) x QTL megaset;
// parallelism comes from the many GWAS inputs. COLOC_COMBINE builds the
// per-trait consensus across strata and methods.

process COLOC_RUN {
    tag "${meta.id ?: meta.trait} - ${meta.ancestry ?: meta.analysis_type}"
    label 'process_medium'

    conda "bioconda::r-coloc bioconda::r-susier conda-forge::r-data.table conda-forge::r-optparse"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/coloc:latest' :
        'your-registry/coloc:latest' }"

    input:
    tuple val(meta), path(gwas), path(qtl_files, stageAs: 'qtl_in/*'), val(qtl_types), path(ld_matrix)
    val gwas_n
    val qtl_n
    val p1
    val p2
    val p12

    // 9 Dec 2026: every table below is written on every run (header only when empty, with a log line), so
    // a GWAS with no testable gene no longer fails the task; the raw coloc output is kept in full
    // (cs_pairs: every coloc summary row; snp_pp: SNP.PP.H4 per SNP), with the genes not tested and why
    // (skipped) and the per-gene variant matching counts (variant_match)
    output:
    tuple val(meta), path("${prefix}.coloc_susie.tsv"),          emit: coloc_susie
    tuple val(meta), path("${prefix}.coloc_susie.cs_pairs.tsv"), emit: coloc_cs_pairs
    tuple val(meta), path("${prefix}.coloc_susie.snp_pp.tsv"),   emit: coloc_snp_pp
    tuple val(meta), path("${prefix}.coloc_skipped.tsv"),        emit: coloc_skipped
    tuple val(meta), path("${prefix}.coloc_variant_match.tsv"),  emit: coloc_variant_match
    tuple val(meta), path("${prefix}.coloc_errors.tsv"),         emit: coloc_errors, optional: true
    tuple val(meta), path("${prefix}.hyprcoloc.tsv"),            emit: hyprcoloc, optional: true
    tuple val(meta), path("${prefix}.opera.tsv"),                emit: opera, optional: true
    tuple val(meta), path("${prefix}.opera.significant.tsv"),    emit: opera_significant, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.ancestry ?: meta.analysis_type ?: 'meta'}.${meta.trait}"
    def ld_arg = ld_matrix ? "--ld ${ld_matrix}" : ''
    def s_arg  = meta.case_prop ? "--gwas_s ${meta.case_prop}" : ''
    // OWNER DECISION, open: the coloc trait type of a survival (time-to-event) GWAS. Current behaviour kept:
    // anything not binary runs as quant; the task log says so for a survival trait
    def gtype  = meta.binary ? 'cc' : 'quant'
    def surv_note = meta.survival ? "echo 'NOTE: ${meta.trait} is a survival trait; coloc runs it as --gwas_type quant (current behaviour). Which coloc trait type a survival GWAS should take is an open owner decision.' >&2" : ''
    // a sample size left unset (null) is not passed: run_colocalization.R then refuses with a message, or reads
    // the QTL table's own n column (it used to receive the string "null")
    def gn_arg = (gwas_n != null && "${gwas_n}" != 'null') ? "--gwas_n ${gwas_n}" : ''
    def qn_arg = (qtl_n  != null && "${qtl_n}"  != 'null') ? "--qtl_n ${qtl_n}"  : ''
    // stage pooled QTL files as <type>.harmonized.tsv.gz (what the script expects)
    def stage = [qtl_files instanceof List ? qtl_files : [qtl_files], qtl_types instanceof List ? qtl_types : [qtl_types]]
        .transpose().collect { f, t -> "ln -sf \$(readlink -f ${f}) qtl/${t}.harmonized.tsv.gz" }.join('\n    ')
    """
    mkdir -p qtl
    ${stage}
    ${surv_note}

    run_colocalization.R \\
        --gwas ${gwas} \\
        ${gn_arg} \\
        --gwas_type ${gtype} \\
        ${s_arg} \\
        --qtl_dir qtl \\
        ${qn_arg} \\
        --qtl_types ${(qtl_types instanceof List ? qtl_types : [qtl_types]).join(',')} \\
        --methods coloc_susie,hyprcoloc,opera \\
        --run_opera \\
        ${ld_arg} \\
        --p1 ${p1} --p2 ${p2} --p12 ${p12} \\
        --output_prefix ${prefix} \\
        --threads ${task.cpus} \\
        --verbose \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coloc: \$(Rscript -e "cat(as.character(packageVersion('coloc')))" 2>/dev/null || echo unknown)
        susieR: \$(Rscript -e "cat(as.character(packageVersion('susieR')))" 2>/dev/null || echo unknown)
        hyprcoloc: \$(Rscript -e "cat(tryCatch(as.character(packageVersion('hyprcoloc')), error=function(e) 'not installed'))")
    END_VERSIONS
    """
}

process COLOC_COMBINE {
    tag "${meta.trait}"
    label 'process_low'

    // Per-trait consensus across strata (EUR, AAC, LAT1, LAT2, ..., meta) and methods
    conda "conda-forge::r-data.table"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/coloc:latest' :
        'your-registry/coloc:latest' }"

    input:
    tuple val(meta), path(result_files, stageAs: 'results/*')

    output:
    tuple val(meta), path("${prefix}.coloc_combined.tsv"),   emit: combined
    tuple val(meta), path("${prefix}.coloc_consensus.tsv"),  emit: consensus
    tuple val(meta), path("${prefix}.method_comparison.tsv"), emit: comparison
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.trait}"
    """
    #!/usr/bin/env Rscript
    library(data.table)

    # The method label goes in `method`. coloc_susie.tsv has a method column of its own (coloc.susie, or
    # coloc.abf and why): it is kept as method_detail (9 Dec 2026: d[, method := method] read the file's
    # column, not the label, so coloc.susie and coloc.abf rows of one gene counted as two methods)
    load_set <- function(pattern, label) {
        fs <- list.files("results", pattern = pattern, full.names = TRUE)
        if (length(fs) == 0) return(data.table())
        rbindlist(lapply(fs, function(f) {
            d <- fread(f)
            if ("method" %in% names(d)) setnames(d, "method", "method_detail")
            # set(), not d[, method := label]: inside j a column named label or f would be read instead
            set(d, j = "method", value = rep(label, nrow(d)))
            set(d, j = "source_file", value = rep(basename(f), nrow(d)))
            set(d, j = "stratum", value = rep(sub("^[^.]+\\\\.([^.]+)\\\\..*\$", "\\\\1", basename(f)), nrow(d)))
            d
        }), fill = TRUE)
    }
    cs <- load_set("coloc_susie\\\\.tsv\$", "coloc_susie")
    hy <- load_set("hyprcoloc\\\\.tsv\$",  "hyprcoloc")
    op <- load_set("opera\\\\.tsv\$",      "opera")
    all <- rbindlist(list(cs, hy, op), fill = TRUE)
    if (nrow(all) == 0) all <- data.table(gene = character(), method = character())

    if (!"PP4" %in% names(all)) all[, PP4 := NA_real_]
    if (!"smr_p" %in% names(all)) all[, smr_p := NA_real_]
    if (!"posterior_prob" %in% names(all)) all[, posterior_prob := NA_real_]
    if (!"qtl_type" %in% names(all)) all[, qtl_type := NA_character_]

    fwrite(all, "${prefix}.coloc_combined.tsv", sep = "\\t")

    # A HyPrColoc row tests one gene across several QTL types: its qtl_type is ';'-joined (eqtl;sqtl).
    # For the consensus it counts once under each of them, so it meets that gene's coloc_susie / opera rows
    # (9 Dec 2026: HyPrColoc had no qtl_type, landed in an NA row of its own, and never added to n_methods).
    # The combined table above keeps the raw row.
    qt <- as.character(all[["qtl_type"]])
    parts <- strsplit(qt, ";", fixed = TRUE)
    parts[lengths(parts) == 0] <- list(NA_character_)
    byqt <- all[rep(seq_len(nrow(all)), lengths(parts))]
    if (nrow(byqt) > 0) byqt[, qtl_type := trimws(unlist(parts))]

    # Consensus per gene x QTL type: how many methods / strata support it
    cons <- byqt[!is.na(gene), .(
        n_methods = length(unique(method)),
        methods = paste(sort(unique(method)), collapse = ";"),
        n_strata = length(unique(stratum)),
        strata = paste(sort(unique(stratum)), collapse = ";"),
        max_pp4 = suppressWarnings(max(PP4, na.rm = TRUE)),
        max_hyprcoloc_pp = suppressWarnings(max(posterior_prob, na.rm = TRUE)),
        min_smr_p = suppressWarnings(min(smr_p, na.rm = TRUE))
    ), by = .(gene, qtl_type)]
    cons[is.infinite(max_pp4), max_pp4 := NA]; cons[is.infinite(max_hyprcoloc_pp), max_hyprcoloc_pp := NA]; cons[is.infinite(min_smr_p), min_smr_p := NA]
    cons[, confidence := fifelse(n_methods >= 2 & (max_pp4 >= 0.8 | max_hyprcoloc_pp >= 0.8 | min_smr_p < 0.05), "high",
                         fifelse(max_pp4 >= 0.5 | max_hyprcoloc_pp >= 0.5 | min_smr_p < 0.05, "medium", "low"))]
    cons[is.na(confidence), confidence := "low"]
    setorder(cons, -n_methods, -max_pp4, na.last = TRUE)
    fwrite(cons, "${prefix}.coloc_consensus.tsv", sep = "\\t")

    comp <- byqt[, .(n_genes = length(unique(gene)),
                    n_significant = sum(PP4 >= 0.8 | posterior_prob >= 0.8 | smr_p < 0.05, na.rm = TRUE)),
                by = .(method, stratum, qtl_type)]
    fwrite(comp, "${prefix}.method_comparison.tsv", sep = "\\t")
    cat("Combined", nrow(all), "rows;", nrow(cons), "gene x QTL-type consensus entries;",
        sum(cons\$confidence == "high"), "high confidence\\n")

    writeLines(c('"${task.process}":', '    coloc_combine: "2.0.0"'), "versions.yml")
    """
}
