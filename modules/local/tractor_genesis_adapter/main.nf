// Tractor -> GENESIS Adapter Module
// Local ancestry-aware association with kinship, for ALL trait types through
// ONE conditional score-test engine so results are comparable across traits:
//   binary        (MRD)          : GENESIS logistic mixed-model null
//   quantitative                 : GENESIS linear mixed-model null
//   survival      (OS, relapse)  : Cox null + martingale-residual score test; per analysis (the
//                                  Tractor group), as the SLURM path (RL-4, 1 Dec 2026): Cox on the
//                                  group's unrelated set (UNRELATED_SET), or coxme frailty on the GRM
//                                  when survival_relatedness = auto finds more than 5 % related; spagrm
//                                  (2 Dec 2026): everyone, P_TOTAL by SPAGRM, the group's PLINK hard calls
//                                  (relatedness/) giving the relatives' pairwise IBD
// Thin wrapper - all logic lives in bin/tractor_genesis_adapter.R

process TRACTOR_GENESIS {
    tag "$meta.id - $meta.ancestry - $meta.trait ($model)"
    label 'process_high'

    conda "bioconda::bioconductor-genesis=2.32.0 bioconda::bioconductor-seqarray bioconda::bioconductor-seqvartools conda-forge::r-survival conda-forge::r-coxme conda-forge::r-grab conda-forge::r-matrix conda-forge::r-data.table conda-forge::r-optparse"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/tractor-genesis:latest' :
        'your-registry/tractor-genesis:latest' }"

    input:
    tuple val(meta), path(ancestry_dosages), path(haplotype_counts), path(phenotype), path(relatedness, stageAs: 'relatedness/*')
    path kinship_matrix
    val covariate_cols

    // A stratum below --min_stratum_n analysable samples is skipped by the adapter (exit 0, no
    // results; status skipped_below_min_stratum_n in <prefix>.run_counts.tsv), as on the SLURM path:
    // every results output is therefore optional, and the counts file is the one that always exists.
    output:
    tuple val(meta), path("${prefix}.run_counts.tsv"),                       emit: run_counts
    tuple val(meta), path("${prefix}.tractor_genesis.tsv.gz"),               emit: sumstats, optional: true
    tuple val(meta), path("${prefix}.tractor_genesis.genomic_order.tsv.gz"), emit: genomic_order, optional: true
    tuple val(meta), path("${prefix}.tractor_genesis.top_hits.tsv"),         emit: top_hits, optional: true
    tuple val(meta), path("${prefix}.tractor_genesis.significant.tsv"),      emit: significant, optional: true
    tuple val(meta), path("${prefix}.tractor_genesis.heterogeneous.tsv"),    emit: heterogeneous, optional: true
    tuple val(meta), path("${prefix}.tractor_genesis.*_specific.tsv"),       emit: ancestry_specific, optional: true
    tuple val(meta), path("${prefix}.null_model.rds"),                       emit: null_model, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.${meta.ancestry}.${meta.trait}"
    model = meta.model ?: (meta.survival ? 'survival' : (meta.binary ? 'binary' : 'quantitative'))
    def surv_args    = model == 'survival' ? "--time_col ${meta.time_col} --event_col ${meta.event_col}" : ''
    def covar_arg    = covariate_cols ? "--covariates ${covariate_cols}" : ''
    // Relatives in a survival trait (RL-4): UNRELATED_SET's decision table, the group's kept list and the kinship it
    // was chosen on (relatedness/), as the SLURM path passes them; auto gets the GRM too (both inputs), unrelated none
    def rel          = relatedness instanceof List ? relatedness : (relatedness ? [relatedness] : [])
    def rel_counts   = rel.find { it.name.endsWith('.counts.tsv') }
    def rel_kept     = rel.find { it.name.endsWith('.kept.txt') }
    def rel_kin      = rel.find { it.name.endsWith('.rds') }
    def rel_bed      = rel.find { it.name.endsWith('.bed') }
    def surv_rel     = params.survival_relatedness ?: 'auto'
    def bin_rel      = params.binary_relatedness ?: 'auto'
    def rel_args     = ''
    if (model == 'binary' && bin_rel == 'grm') {
        rel_args = '--binary_relatedness grm'
    } else if (model == 'binary' && rel_counts) {
        // the binary rule (2 Dec 2026): the group's decision table (its binary_primary), kept list and kinship
        rel_args = "--binary_relatedness ${bin_rel} --relatedness_decision relatedness/${rel_counts.name} --relatedness_analysis ${meta.tractor_group} " +
                   "--unrelated_keep relatedness/${rel_kept.name} --unrelated_kinship relatedness/${rel_kin.name} --unrelated_kin_thresh ${params.survival_kin_thresh}"
    } else if (model == 'survival' && surv_rel == 'frailty') {
        rel_args = '--survival_relatedness frailty'
    } else if (model == 'survival' && surv_rel == 'spagrm' && rel_bed) {
        // SPAGRM (2 Dec 2026): the GRM below, and the group's PLINK hard calls for the relatives' pairwise IBD
        rel_args = "--survival_relatedness spagrm --spagrm_plink relatedness/${rel_bed.baseName}"
    } else if (model == 'survival' && rel_counts) {
        rel_args = "--survival_relatedness ${surv_rel} --relatedness_decision relatedness/${rel_counts.name} --relatedness_analysis ${meta.tractor_group} " +
                   "--unrelated_keep relatedness/${rel_kept.name} --unrelated_kinship relatedness/${rel_kin.name} --unrelated_kin_thresh ${params.survival_kin_thresh}"
    }
    def kinship_arg  = (kinship_matrix && !(model == 'survival' && surv_rel == 'unrelated' && rel_counts) && !(model == 'binary' && bin_rel == 'unrelated' && rel_counts)) ? "--kinship ${kinship_matrix}" : ''
    def ref_arg      = meta.ref_ancestry ? "--ref_ancestry ${meta.ref_ancestry}" : ''
    // MultiSuSiE fine-mapping (single_trait_fm / multi_ancestry_fm = 'multisusie'; docs/methods/MULTISUSIE.md) reads each
    // stratum's null model (its tested samples, N, events, residual variance): kept as <prefix>.null_model.rds then, as
    // the SLURM path keeps results/gwas/<trait>/<stratum>/null_model.rds. task.ext.keep_null_model overrides
    def fm_multi     = params.related_traits ? params.multi_ancestry_fm : params.single_trait_fm
    def keep_null    = task.ext.keep_null_model != null ? task.ext.keep_null_model :
                       (params.fine_mapping && fm_multi == 'multisusie' && model in ['survival', 'quantitative'])
    def null_arg     = keep_null ? "--null_model_rds ${prefix}.null_model.rds" : ''
    // TRACTOR_EXTRACT_TRACTS writes <id>.dosage.<LABEL>.txt.gz / <id>.hapcount.<LABEL>.txt.gz, named by
    // ancestry label (the SLURM route's names, bin/la_to_tractor.sh), so bin/tractor_io.R finds them by
    // label. The index map below (meta.tractor_pops in order) is used only for files numbered by
    // position, which this pipeline no longer writes; it never decides which file is which label here.
    def tractor_prefix = ancestry_dosages[0].name.replaceAll(/\.dosage\..*$/, '')
    """
    printf 'anc_index\\tlabel\\n' > ancestry_index_map.tsv
    i=0; for a in \$(echo "${meta.tractor_pops}" | tr ',' ' '); do printf '%s\\t%s\\n' "\$i" "\$a" >> ancestry_index_map.tsv; i=\$((i + 1)); done

    tractor_genesis_adapter.R \\
        --tractor_prefix ${tractor_prefix} \\
        --phenotype ${phenotype} \\
        --trait ${meta.trait} \\
        --model ${model} \\
        ${surv_args} \\
        --ancestries ${meta.tractor_pops} \\
        --ancestry_index_map ancestry_index_map.tsv \\
        ${ref_arg} \\
        ${covar_arg} \\
        ${kinship_arg} \\
        ${rel_args} \\
        --mac_min ${params.tractor_mac_min ?: 10} \\
        --min_stratum_n ${params.min_stratum_n ?: 50} \\
        --output_prefix ${prefix} \\
        ${null_arg} \\
        --threads ${task.cpus} \\
        --verbose \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tractor_genesis_adapter: "2.0.0"
        genesis: \$(Rscript -e "cat(as.character(packageVersion('GENESIS')))")
        survival: \$(Rscript -e "cat(as.character(packageVersion('survival')))")
        coxme: \$(Rscript -e "cat(tryCatch(as.character(packageVersion('coxme')), error=function(e) 'not installed'))")
        GRAB: \$(Rscript -e "cat(tryCatch(as.character(packageVersion('GRAB')), error=function(e) 'not installed'))")
        R: \$(Rscript -e "cat(R.version.string)")
    END_VERSIONS
    """
}
