process COLOC {
    tag "$meta.trait - $qtl_type"
    label 'process_medium'

    conda "bioconda::r-coloc=5.2.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-coloc:5.2.0' :
        'quay.io/biocontainers/r-coloc:5.2.0' }"

    input:
    tuple val(meta), path(gwas_sumstats), val(qtl_type), path(qtl_sumstats)
    val p1
    val p2
    val p12

    output:
    tuple val(meta), path("${prefix}.coloc_results.tsv"), emit: results
    tuple val(meta), path("${prefix}.coloc_sensitivity.pdf"), emit: sensitivity
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.trait}.${qtl_type}"
    // 9 Dec 2026: this process called run_coloc.R, which does not exist in bin/ (and no workflow includes it).
    // It refuses, naming the process that does the work, instead of failing on a missing script.
    """
    echo "REFUSED: the process COLOC in modules/local/coloc is not implemented: it called run_coloc.R, which does not exist." \\
         "Colocalization runs in the process COLOC_RUN of modules/local/colocalization (bin/run_colocalization.R), via subworkflows/colocalization." >&2
    exit 1
    """
}
