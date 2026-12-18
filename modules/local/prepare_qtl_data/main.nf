// 9 Dec 2026: both processes call bin/prepare_qtl_data.py (tested by tests/test_prepare_qtl_data.sh).
// PREPARE_QTL_DATA writes the gene column as `gene` (it wrote gene_id, which run_colocalization.R did not
// read, so no gene was tested) and refuses a table it cannot use. POOL_QTL_DATASETS no longer pools: it
// stacks the datasets of one QTL type, every row kept with its `dataset` label (it kept, per variant-gene,
// the row with the smallest p across studies), and run_colocalization.R tests each dataset on its own.
process PREPARE_QTL_DATA {
    tag "$name"
    label 'process_low'

    conda "conda-forge::python=3.11 conda-forge::pandas conda-forge::pyyaml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.0.0' :
        'quay.io/biocontainers/pandas:2.0.0' }"

    input:
    tuple val(name), val(type), path(qtl_file)

    output:
    tuple val(name), val(type), path("${name}.standardized.tsv.gz"), emit: standardized
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    prepare_qtl_data.py standardize --name '${name}' --type '${type}' --input '${qtl_file}' --output '${name}.standardized.tsv.gz'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import sys; print(sys.version.split()[0])')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """
}

process POOL_QTL_DATASETS {
    // The name is kept for the subworkflow; it stacks the datasets of one QTL type (no pooling across studies)
    tag "$type"
    label 'process_medium'

    conda "conda-forge::python=3.11 conda-forge::pandas"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.0.0' :
        'quay.io/biocontainers/pandas:2.0.0' }"

    input:
    tuple val(type), val(names), path(qtl_files)

    output:
    tuple val(type), path("${type}.by_dataset.tsv.gz"), emit: pooled
    tuple val(type), path("${type}.by_dataset_stats.json"), emit: stats
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def ns = (names instanceof List ? names : [names]).collect { "'${it}'" }.join(' ')
    def fs = (qtl_files instanceof List ? qtl_files : [qtl_files]).collect { "'${it}'" }.join(' ')
    """
    prepare_qtl_data.py stack --type '${type}' --names ${ns} --inputs ${fs} \\
        --output '${type}.by_dataset.tsv.gz' --stats '${type}.by_dataset_stats.json'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import sys; print(sys.version.split()[0])')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """
}

// The QTL datasets of one GWAS ancestry stratum: bin/select_qtl_by_ancestry.py reads the config's
// pooling_strategy (and stratum_qtl_group for strata that use another group's sources, e.g. LAT1 -> HISP) and
// the samplesheet's declared ancestry of each dataset. 18 Dec 2026: this process was defined but never called,
// and its inline code read only primary / secondary, so HISP (public_primary / public_secondary) selected
// nothing; it now runs from subworkflows/colocalization for every ancestry-stratified GWAS stratum.
// unmatched: 'fail' (default) stops the run for a stratum with no QTL group or no dataset of it in this run;
// 'skip' writes a header-only table, and the subworkflow then leaves that stratum out of colocalization.
process SELECT_QTL_BY_ANCESTRY {
    tag "$stratum"
    label 'process_low'

    conda "conda-forge::python=3.11 conda-forge::pandas conda-forge::pyyaml"
    // The script imports yaml: the pandas-only biocontainer it used before had no confirmed PyYAML. The image is
    // built from containers/qtl_select/Dockerfile (pandas + PyYAML, pinned; the build imports both).
    container "${params.qtl_select_container}"

    input:
    tuple val(stratum), path(qtl_config), path(available_datasets)
    val unmatched

    output:
    tuple val(stratum), path("${stratum}.selected_qtl_datasets.tsv"), emit: selected
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    select_qtl_by_ancestry.py --stratum '${stratum}' --config '${qtl_config}' --available '${available_datasets}' \\
        --unmatched ${unmatched} --out '${stratum}.selected_qtl_datasets.tsv'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import sys; print(sys.version.split()[0])')
        pyyaml: \$(python3 -c 'import yaml; print(yaml.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'stratum\\tqtl_group\\tdataset\\tqtl_type\\trole\\tsource\\n' > '${stratum}.selected_qtl_datasets.tsv'
    awk -F'\\t' -v s='${stratum}' 'NR > 1 { print s "\\tstub\\t" \$1 "\\t" \$2 "\\tstub\\tstub" }' '${available_datasets}' >> '${stratum}.selected_qtl_datasets.tsv'
    printf '"${task.process}":\\n    python: stub\\n' > versions.yml
    """
}
