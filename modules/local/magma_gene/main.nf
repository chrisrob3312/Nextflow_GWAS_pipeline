process MAGMA_GENE {
    tag "${meta.id ?: meta.trait} - ${meta.trait}"
    label 'process_medium'

    conda "bioconda::magma=1.10"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/magma:1.10--h9f5acd7_0' :
        'quay.io/biocontainers/magma:1.10--h9f5acd7_0' }"

    input:
    tuple val(meta), path(pval_file), path(genes_annot), path(n_spec)   // from MAGMA_ANNOTATE; n_spec: 'ncol=N' or 'N=<n>'
    path magma_reference, stageAs: 'ref/*'                // a PLINK LD reference: <prefix>.bed/bim/fam, or a directory of them (one per ancestry: <ANCESTRY>.bed ...)

    output:
    tuple val(meta), path("${prefix}.genes.out"), emit: genes      // MAGMA's own outputs, unfiltered
    tuple val(meta), path("${prefix}.genes.raw"), emit: raw
    tuple val(meta), path("${prefix}.log"),       emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.trait}"
    def anc = meta.ancestry ?: ''
    """
    # The LD reference: bin/magma_pick_bfile.sh picks the one .bed staged, or, from a directory of several,
    # the one named after this GWAS's ancestry; anything else stops with the list of what is there.
    BFILE=\$(magma_pick_bfile.sh ref '${anc}')
    NSPEC=\$(cat ${n_spec})
    echo "MAGMA_GENE: LD reference \$BFILE; sample size \$NSPEC"

    magma \\
        --bfile \$BFILE \\
        --pval ${pval_file} \$NSPEC \\
        --gene-annot ${genes_annot} \\
        --out ${prefix} \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        magma: \$(magma --version 2>&1 | head -1 | sed 's/MAGMA version: //')
    END_VERSIONS
    """
}
