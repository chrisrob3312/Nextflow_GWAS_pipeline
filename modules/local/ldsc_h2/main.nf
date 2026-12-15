process LDSC_H2 {
    tag "$meta.id - $meta.ancestry - $meta.trait"
    label 'process_medium'

    conda "bioconda::ldsc=1.0.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ldsc:1.0.1--pyhdfd78af_2' :
        'quay.io/biocontainers/ldsc:1.0.1--pyhdfd78af_2' }"

    input:
    tuple val(meta), path(munged_sumstats)
    path ld_reference_dir

    output:
    tuple val(meta), path("${prefix}.h2.log"), emit: h2              // LDSC's own log, as written
    tuple val(meta), path("${prefix}.h2_results.tsv"), emit: results
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.${meta.ancestry}.${meta.trait}"
    def ancestry_ld = meta.ancestry ?: 'EUR'
    // Liability scale for a binary trait: --samp-prev / --pop-prev when both are given (one value, or
    // ANCESTRY=value pairs: 'EUR=0.3,AFR=0.25'); without them the h2 is on the observed scale only (logged)
    def prevOf = { v -> if (!v) return ''; def s = v.toString(); if (!s.contains('=')) return s
                        def hit = s.split(',').collect { it.trim() }.find { it.startsWith("${ancestry_ld}=") }
                        hit ? hit.split('=', 2)[1] : '' }
    def samp_prev = meta.binary ? prevOf(params.ldsc_samp_prev) : ''
    def pop_prev  = meta.binary ? prevOf(params.ldsc_pop_prev) : ''
    def prev_args = (samp_prev && pop_prev) ? "--samp-prev ${samp_prev} --pop-prev ${pop_prev}" : ''
    def prev_note = !meta.binary ? '' : (prev_args ? "liability scale: --samp-prev ${samp_prev} --pop-prev ${pop_prev}" :
                    "binary trait without ldsc_samp_prev / ldsc_pop_prev for ${ancestry_ld}: h2 on the observed scale only (no liability-scale h2)")
    def prev_echo = prev_note ? "echo 'LDSC_H2: ${prev_note}'" : ''
    """
    # LD Score regression SNP-heritability. The LD scores must match this GWAS's ancestry
    if ! ls ${ld_reference_dir}/${ancestry_ld}/ld.*l2.ldscore* >/dev/null 2>&1; then
        echo "ERROR: LDSC_H2: no LD scores for ancestry ${ancestry_ld}: expected ${ld_reference_dir}/${ancestry_ld}/ld.<chr>.l2.ldscore.gz and weights.<chr>.l2.ldscore.gz (params.ld_reference_dir/<ANCESTRY>/)" >&2
        exit 1
    fi
    ${prev_echo}

    ldsc.py \\
        --h2 ${munged_sumstats} \\
        --ref-ld-chr ${ld_reference_dir}/${ancestry_ld}/ld. \\
        --w-ld-chr ${ld_reference_dir}/${ancestry_ld}/weights. \\
        --out ${prefix}.h2 \\
        ${prev_args} \\
        $args

    # One-row table from LDSC's log (negative and scientific values kept as printed; the log is published too)
    ldsc_helpers.py parse-h2 --log ${prefix}.h2.log --trait ${meta.trait} --ancestry ${meta.ancestry} --output ${prefix}.h2_results.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ldsc: \$(ldsc.py --version 2>&1 | head -1 || echo "1.0.1")
    END_VERSIONS
    """
}
