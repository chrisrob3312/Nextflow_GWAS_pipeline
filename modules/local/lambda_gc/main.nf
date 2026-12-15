// Genomic inflation factor per GWAS
process LAMBDA_GC {
    tag "${meta.id} - ${meta.trait}"
    label 'process_single'

    conda "conda-forge::r-data.table"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/gwas-r:latest' :
        'your-registry/gwas-r:latest' }"

    input:
    tuple val(meta), path(sumstats)

    output:
    tuple val(meta), path("${prefix}.lambda.txt"), emit: lambda
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.trait}"
    """
    #!/usr/bin/env Rscript
    # Column handling for every GWAS layout lives in bin/sumstats_utils.R (read_sumstats_std), the P column
    # rule too: a per-stratum file keeps P_JOINT, Tractor's joint test; the pooled file's P_JOINT is Fisher's
    # combination of the strata's (its '## P_JOINT=' line), descriptive, not a test, so P_TOTAL is used there
    # (30 Nov 2026). The column used is written to the lambda file (p_col).
    helper <- Sys.which("sumstats_utils.R")
    if (!nzchar(helper)) stop("bin/sumstats_utils.R is not on PATH")
    source(helper)
    ss <- read_sumstats_std("${sumstats}")
    p <- ss\$P
    chisq <- qchisq(p, df = 1, lower.tail = FALSE)
    lambda <- median(chisq) / qchisq(0.5, df = 1)
    writeLines(c(paste0("lambda_gc\\t", signif(lambda, 4)), paste0("n_variants\\t", length(p)),
                 paste0("source_format\\t", attr(ss, "source_format")), paste0("p_col\\t", attr(ss, "p_col"))), "${prefix}.lambda.txt")
    cat("lambda GC:", signif(lambda, 4), "(", attr(ss, "p_col"), ",", attr(ss, "source_format"), ")\\n")
    writeLines(c('"${task.process}":', '    lambda_gc: "1.0.0"'), "versions.yml")
    """
}
