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

process SELECT_QTL_BY_ANCESTRY {
    tag "$target_ancestry"
    label 'process_low'

    conda "conda-forge::python=3.11 conda-forge::pandas conda-forge::pyyaml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.0.0' :
        'quay.io/biocontainers/pandas:2.0.0' }"

    input:
    val target_ancestry
    path qtl_config
    path available_datasets

    output:
    path "${target_ancestry}.selected_qtl_datasets.txt", emit: selected
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    #!/usr/bin/env python3

    import yaml
    import sys

    # Load QTL configuration
    with open("${qtl_config}", 'r') as f:
        config = yaml.safe_load(f)

    # Get pooling strategy for target ancestry
    target = "${target_ancestry}"
    strategy = config.get('pooling_strategy', {}).get(target, {})

    primary = strategy.get('primary', [])
    secondary = strategy.get('secondary', [])

    # Load available datasets
    available = set()
    with open("${available_datasets}", 'r') as f:
        for line in f:
            available.add(line.strip())

    # Select datasets
    selected = []
    for ds in primary:
        if ds in available:
            selected.append(f"{ds}\\tprimary")
    for ds in secondary:
        if ds in available:
            selected.append(f"{ds}\\tsecondary")

    with open("${target_ancestry}.selected_qtl_datasets.txt", 'w') as f:
        f.write("\\n".join(selected))

    print(f"Selected {len(selected)} QTL datasets for {target}", file=sys.stderr)

    with open("versions.yml", 'w') as f:
        f.write('"${task.process}":\\n')
        f.write('    python: "' + sys.version.split()[0] + '"\\n')
    """
}
