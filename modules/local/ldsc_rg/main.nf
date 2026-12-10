process LDSC_RG {
    tag "$meta.trait - $meta.anc1 vs $meta.anc2"
    label 'process_medium'

    conda "bioconda::ldsc=1.0.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ldsc:1.0.1--pyhdfd78af_2' :
        'quay.io/biocontainers/ldsc:1.0.1--pyhdfd78af_2' }"

    input:
    tuple val(meta), path(munged1), path(munged2)
    path ld_reference_dir

    output:
    tuple val(meta), path("${prefix}.rg.log"), emit: rg               // LDSC's own log, as written
    tuple val(meta), path("${prefix}.rg_results.tsv"), emit: results  // carries a 'warning' column (below)
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.trait}.${meta.anc1}_vs_${meta.anc2}"
    """
    # TODO(owner decision): the cross-ancestry genetic-correlation method. Standard LDSC rg with ONE ancestry's
    # (EUR) LD scores for two different ancestries is NOT a valid cross-ancestry estimate (Popcorn / S-LDXR use
    # ancestry-specific LD); it is run as before and every result row says so in its 'warning' column
    echo "WARNING: LDSC_RG ${meta.trait} ${meta.anc1} vs ${meta.anc2}: EUR LD scores for both ancestries; not a valid cross-ancestry rg (method: owner decision pending)" >&2

    ldsc.py \\
        --rg ${munged1},${munged2} \\
        --ref-ld-chr ${ld_reference_dir}/EUR/ld. \\
        --w-ld-chr ${ld_reference_dir}/EUR/weights. \\
        --out ${prefix}.rg \\
        $args

    # One-row table from LDSC's log (negative and scientific values kept; the log is published too)
    ldsc_helpers.py parse-rg --log ${prefix}.rg.log --trait ${meta.trait} --anc1 ${meta.anc1} --anc2 ${meta.anc2} \\
        --ld-scores EUR --output ${prefix}.rg_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ldsc: \$(ldsc.py --version 2>&1 | head -1 || echo "1.0.1")
    END_VERSIONS
    """
}
