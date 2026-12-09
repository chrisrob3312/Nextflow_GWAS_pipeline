// MAGMA annotation (SNP -> gene) and functional summary

process MAGMA_ANNOTATE {
    tag "${meta.id ?: meta.trait} - ${meta.trait}"
    label 'process_low'

    conda "bioconda::magma=1.10 conda-forge::r-data.table"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/magma:1.10--h9f5acd7_0' :
        'quay.io/biocontainers/magma:1.10--h9f5acd7_0' }"

    input:
    tuple val(meta), path(sumstats)   // the FULL per-variant table (ID CHR POS, P, N), not a filtered one
    path gene_loc           // MAGMA gene location file (NCBI build matching genome_build)
    val window              // e.g. '35,10' (kb upstream, downstream)
    val n_given             // sample size when the table has no N column (meta.n / params.magma_n), or ''

    output:
    tuple val(meta), path("${prefix}.pval.txt"), path("${prefix}.genes.annot"), path("${prefix}.magma_n.txt"), emit: annotated
    tuple val(meta), path("${prefix}.log"), emit: log                      // MAGMA's own log, unfiltered
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.trait}"
    def n_arg = n_given ? "--n ${n_given}" : ''
    // The P column of a Tractor-GENESIS / POOLED table is an OPEN OWNER DECISION (params.magma_p_col): without it
    // magma_inputs.R refuses such a table, naming the decision; a standard single-P table keeps its own P
    def p_arg = params.magma_p_col ? "--p-col '${params.magma_p_col}'" : ''
    """
    # SNP location (SNP CHR BP), P value (SNP P [N]) and the sample-size argument (ncol=N from the table's N
    # column, else N=<n_given>; no default: bin/magma_inputs.R stops, saying what to set, when there is neither)
    magma_inputs.R --sumstats ${sumstats} --out ${prefix} ${n_arg} ${p_arg}

    magma --annotate window=${window} \\
          --snp-loc ${prefix}.snploc.txt \\
          --gene-loc ${gene_loc} \\
          --out ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        magma: \$(magma --version 2>&1 | head -1 | sed 's/MAGMA version: //')
    END_VERSIONS
    """
}

process FUNCTIONAL_SUMMARY {
    tag "functional_summary"
    label 'process_single'

    conda "conda-forge::r-data.table"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/gwas-r:latest' :
        'your-registry/gwas-r:latest' }"

    input:
    path result_files, stageAs: 'results/*'

    output:
    path "functional_summary.tsv", emit: summary
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    #!/usr/bin/env Rscript
    library(data.table)
    fs <- list.files("results", full.names = TRUE)
    rows <- lapply(fs, function(f) {
        x <- tryCatch(fread(f), error = function(e) NULL)
        if (is.null(x) || nrow(x) == 0) return(NULL)
        pc <- intersect(c("P", "P_JOINT", "pvalue"), names(x))[1]
        data.table(file = basename(f), n_rows = nrow(x),
                   n_signif_0.05_bonf = if (!is.na(pc)) sum(x[[pc]] < 0.05 / nrow(x), na.rm = TRUE) else NA_integer_,
                   top = if (!is.na(pc) && "GENE" %in% names(x)) x[which.min(x[[pc]])][["GENE"]] else NA_character_)
    })
    out <- rbindlist(rows); if (nrow(out) == 0) out <- data.table(note = "no functional results")
    fwrite(out, "functional_summary.tsv", sep = "\\t")
    writeLines(c('"${task.process}":', '    functional_summary: "1.0.0"'), "versions.yml")
    """
}
