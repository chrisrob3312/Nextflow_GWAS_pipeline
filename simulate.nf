#!/usr/bin/env nextflow
/*
 * simulate.nf - simulation study entry point for the Tractor-GENESIS GWAS package.
 *
 *   nextflow run simulate.nf -profile slurm --sim_replicates 100
 *   nextflow run simulate.nf --sim_scenarios sim/my_grid.tsv --sim_groups heterogeneity,relatedness
 *   nextflow run simulate.nf --sim_engine_check true        # also run the R engine on each scenario's first replicate
 *
 * Each row of the scenario table becomes one SIM_SCENARIO task (all replicates of that scenario);
 * SIM_AGGREGATE combines them into summary tables, a Markdown report and plots.
 * The same scenario table drives slurm/submit_simulations.sh for a pure-SLURM run.
 */
nextflow.enable.dsl = 2

params.sim_scenarios    = params.sim_scenarios    ?: "${projectDir}/sim/scenarios.tsv"
params.sim_replicates   = params.sim_replicates   ?: 50
params.sim_groups       = params.sim_groups       ?: ''          // comma list of scenario groups; empty = all
params.sim_ids          = params.sim_ids          ?: ''          // comma list of scenario ids; empty = all
params.sim_extra_args   = params.sim_extra_args   ?: ''          // appended to every evaluator call
params.sim_engine_check = params.sim_engine_check ?: false
params.outdir           = params.outdir           ?: 'results'
params.publish_dir_mode = params.publish_dir_mode ?: 'copy'

include { SIM_SCENARIO; SIM_AGGREGATE; SIM_ENGINE_CHECK } from './modules/local/simulation/main'

workflow SIMULATION_STUDY {
    main:
    def groups = params.sim_groups ? params.sim_groups.tokenize(',') : []
    def ids    = params.sim_ids    ? params.sim_ids.tokenize(',')    : []
    def extra  = params.sim_extra_args + (params.sim_engine_check ? ' --write-files --write-variant-results' : '')

    ch_scen = Channel.fromPath(params.sim_scenarios, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .filter { row -> (!groups || groups.contains(row.group)) && (!ids || ids.contains(row.scenario_id)) }
        .map { row ->
            def a = row.args
            def tt = (a =~ /--trait-type\s+(\S+)/)
            def an = (a =~ /--ancestries\s+(\S+)/)
            def meta = [id: row.scenario_id, group: row.group,
                        trait_type: tt ? tt[0][1] : 'binary',
                        ancestries: an ? an[0][1] : 'EUR,AFR,AMR']
            tuple(meta, a)
        }

    SIM_SCENARIO(ch_scen, params.sim_replicates, extra)
    SIM_AGGREGATE(SIM_SCENARIO.out.metrics.map { it[1] }.collect(), file(params.sim_scenarios))

    if (params.sim_engine_check) {
        SIM_ENGINE_CHECK(SIM_SCENARIO.out.cohort_files.join(SIM_SCENARIO.out.variant_results, remainder: true)
                             .map { meta, files, vres -> tuple(meta, files, vres ?: []) })
    }

    emit:
    report = SIM_AGGREGATE.out.report
}

workflow {
    SIMULATION_STUDY()
}
