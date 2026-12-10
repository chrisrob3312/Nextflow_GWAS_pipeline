process LDSC_MUNGE {
    tag "$meta.id - $meta.ancestry - $meta.trait"
    label 'process_low'

    conda "bioconda::ldsc=1.0.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ldsc:1.0.1--pyhdfd78af_2' :
        'quay.io/biocontainers/ldsc:1.0.1--pyhdfd78af_2' }"

    input:
    tuple val(meta), path(sumstats)

    output:
    tuple val(meta), path("${prefix}.sumstats.gz"), emit: munged
    tuple val(meta), path("${prefix}.log"),         emit: log        // munge_sumstats.py's own log, as written
    tuple val(meta), path("${prefix}.munge_prep.log"), emit: prep_log // which column went where (bin/ldsc_helpers.py)
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.${meta.ancestry}.${meta.trait}"
    // HapMap3 SNP list (w_hm3.snplist) from params.ldsc_merge_alleles; none: every SNP kept, said in the log
    def merge_alleles = params.ldsc_merge_alleles ?: ''
    def n_arg      = params.ldsc_n ? "--n ${params.ldsc_n}" : ''
    // Tractor / POOLED / MR-MEGA tables: which effect column LDSC takes is the owner's decision (open);
    // ldsc_helpers.py refuses them unless both are set
    def signed_arg = params.ldsc_signed_col ? "--signed-col '${params.ldsc_signed_col}'" : ''
    def p_arg      = params.ldsc_p_col ? "--p-col '${params.ldsc_p_col}'" : ''
    """
    # The munge input: only the columns LDSC uses, found by NAME in the table's header (REGENIE, SAIGE, PLINK2,
    # BOLT, Tractor with the owner's column choice), "##" lines left out; the raw table is not changed
    ldsc_helpers.py munge-prep \\
        --input ${sumstats} \\
        --output ${prefix}.munge_input.tsv \\
        --args-out ${prefix}.munge_args.txt \\
        --log ${prefix}.munge_prep.log \\
        ${n_arg} ${signed_arg} ${p_arg}

    MERGE=""
    if [ -n "${merge_alleles}" ]; then
        if [ ! -s "${merge_alleles}" ]; then
            echo "ERROR: LDSC_MUNGE: ldsc_merge_alleles = ${merge_alleles} is missing or empty (the HapMap3 SNP list, w_hm3.snplist, from the LDSC reference downloads)" >&2
            exit 1
        fi
        MERGE="--merge-alleles ${merge_alleles}"
    else
        echo "WARNING: params.ldsc_merge_alleles is not set: munge_sumstats.py keeps every SNP instead of the HapMap3 list LDSC recommends (w_hm3.snplist)" | tee -a ${prefix}.munge_prep.log >&2
    fi

    munge_sumstats.py \\
        --sumstats ${prefix}.munge_input.tsv \\
        --out ${prefix} \\
        \$(cat ${prefix}.munge_args.txt) \\
        \$MERGE \\
        $args
    rm -f ${prefix}.munge_input.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ldsc: \$(ldsc.py --version 2>&1 | head -1 || echo "1.0.1")
    END_VERSIONS
    """
}
