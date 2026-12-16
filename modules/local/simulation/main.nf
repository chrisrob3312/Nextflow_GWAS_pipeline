/*
 * Simulation study modules: simulate admixed/related cohorts and compare analysis strategies.
 * All heavy lifting is in bin/simulate_admixed_cohort.py, bin/sim_evaluate_methods.py,
 * bin/sim_aggregate.py (pure Python: numpy + scipy; matplotlib optional for plots).
 */

process SIM_SCENARIO {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/simulations/scenarios", mode: params.publish_dir_mode

    input:
    tuple val(meta), val(scenario_args)
    val replicates
    val extra_args

    output:
    tuple val(meta), path("${meta.id}.metrics.tsv"),          emit: metrics
    tuple val(meta), path("${meta.id}.metrics_summary.tsv"),  emit: summary
    tuple val(meta), path("${meta.id}.run_notes.json"),       emit: notes
    tuple val(meta), path("${meta.id}.rep1.*"), optional: true, emit: cohort_files
    tuple val(meta), path("${meta.id}.variant_results.*.tsv.gz"), optional: true, emit: variant_results

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}
    sim_evaluate_methods.py \\
        --scenario-id ${meta.id} \\
        --out ${meta.id} \\
        --replicates ${replicates} \\
        ${scenario_args} \\
        ${extra_args} \\
        --quiet
    """
}

process SIM_AGGREGATE {
    label 'process_low'
    publishDir "${params.outdir}/simulations", mode: params.publish_dir_mode

    input:
    path metrics
    path scenarios_tsv

    output:
    path "summary.report.md",  emit: report
    path "summary.*.tsv",      emit: tables
    path "summary.plots/*",    optional: true, emit: plots

    script:
    """
    mkdir -p metrics_in
    cp ${metrics} metrics_in/
    sim_aggregate.py --results metrics_in --out summary --scenarios ${scenarios_tsv}
    """
}

process SIM_ENGINE_CHECK {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/simulations/engine", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(cohort_files), path(variant_results)

    output:
    tuple val(meta), path("${meta.id}.engine_metrics.tsv"),       emit: metrics
    tuple val(meta), path("${meta.id}.engine_vs_python.tsv"), optional: true, emit: concordance
    tuple val(meta), path("${meta.id}.tractor_genesis.tsv.gz"),    emit: results

    script:
    def model = meta.trait_type ?: 'binary'
    def pyres = variant_results ? "--python_results ${variant_results[0]}" : ''
    """
    sim_run_engine.R \\
        --prefix ${meta.id}.rep1 \\
        --trait TRAIT \\
        --model ${model} \\
        --ancestries ${meta.ancestries ?: 'EUR,AFR,AMR'} \\
        --out ${meta.id} \\
        ${pyres}
    """
}
