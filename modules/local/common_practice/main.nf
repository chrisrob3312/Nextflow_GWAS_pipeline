// ============================================================================
// The COMMON-PRACTICE association engine (10 Dec 2026; docs/COMMON_PRACTICE_2X2.md)
// ============================================================================
// The comparator of the 2 x 2 design (harmonization {naive merge-first, ours} x engine {common practice, ours}),
// the Nextflow route of slurm/submit_common_practice.sh. Both run bin/common_practice_gwas.sh (one stratum x one
// trait: SAIGE for binary / quantitative traits, SPACox for time-to-event, covariates + PCs within the stratum; the
// tools' raw output kept in <stratum>/raw/) and bin/meta_analyze_strata.R --method fixed --se_source (the IVW across
// strata, METAL's STDERR weighting; unlike METAL, a variant with fewer than 2 contributing strata gets no pooled
// estimate). The tables have our engine's columns (docs/SUMSTATS_SCHEMA.md, --assoc_model standard).
// meta.model: binary | quantitative | survival (else meta.binary ? binary : quantitative). task.ext.args carries
// --min_mac / --king_cutoff / --min_stratum_n / --factor_covariates (conf/modules.config, from params.cp_*);
// task.ext.chroms the chromosomes. Survival traits also get --time_origin / --eoi_col (params.time_origin, params.eoi_col:
// the SLURM route's TIME_ORIGIN / EOI_COL) and --cox_strata (params.cp_cox_strata), so the two routes fit the same model.
// The process gets ONE ancestry's genotypes (the per-ancestry split upstream), so it passes no --strata_file.
// tests/test_common_practice.sh runs this script block (tests/nf_script_extract.py) against the fakes.

process COMMON_PRACTICE_GWAS {
    tag "$meta.ancestry - $meta.trait"
    label 'process_high'

    // Binary / quantitative: the SAIGE 1.3.0 image (step1_fitNULLGLMM.R / step2_SPAtests.R on PATH). It has no SPACox,
    // so a time-to-event task runs in params.cp_spacox_container (an image with R, survival, SPACox and plink2); the
    // subworkflow refuses a survival trait while that is empty. plink2 must be in either: the script stops, naming
    // whichever tool is missing.
    container { meta.model == 'survival' ? params.cp_spacox_container :
        (workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'docker://wzhou88/saige:1.3.0' : 'wzhou88/saige:1.3.0') }

    input:
    tuple val(meta), path(bed), path(bim), path(fam), path(phenotype)
    val covariates     // besides the PCs, e.g. 'sex,age_at_diagnosis'
    val n_pcs          // PCs computed within the stratum
    val time_col       // survival traits: time column ('' otherwise)
    val event_col      // survival traits: event column ('' otherwise)

    output:
    tuple val(meta), path("${stratum}.sumstats.gz"), emit: sumstats, optional: true
    tuple val(meta), path("${stratum}/raw"),         emit: raw
    tuple val(meta), path("${stratum}/run_counts.tsv"), emit: run_counts
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    stratum = meta.ancestry
    def trait = meta.trait
    def model = meta.model ?: (meta.binary ? 'binary' : 'quantitative')
    def bfile = bed.baseName
    def chroms = task.ext.chroms ?: '1-22'
    def surv_args = model == 'survival' ?
        "--time_col ${time_col} --event_col ${event_col} --time_origin ${params.time_origin} --eoi_col ${params.eoi_col}" +
        (params.cp_cox_strata ? " --cox_strata ${params.cp_cox_strata}" : '') : ''
    def args = task.ext.args ?: ''
    def threads = task.cpus
    """
    common_practice_gwas.sh \\
        --bfile ${bfile} \\
        --pheno ${phenotype} \\
        --trait ${trait} \\
        --model ${model} \\
        --stratum ${stratum} \\
        --covariates '${covariates}' \\
        --n_pcs ${n_pcs} \\
        --chroms '${chroms}' \\
        --out_dir . \\
        --threads ${threads} \\
        ${surv_args} ${args}

    cat <<-END_VERSIONS > versions.yml
    "COMMON_PRACTICE_GWAS":
        plink2: \$(plink2 --version 2>&1 | head -1 | cut -d' ' -f2)
        saige: \$(Rscript -e 'cat(tryCatch(as.character(packageVersion("SAIGE")), error = function(e) "not installed"))' 2>/dev/null)
        spacox: \$(Rscript -e 'cat(tryCatch(as.character(packageVersion("SPACox")), error = function(e) "not installed"))' 2>/dev/null)
    END_VERSIONS
    """
}

process COMMON_PRACTICE_META {
    tag "$trait_meta.trait"
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/gwas-r:latest' :
        'your-registry/gwas-r:latest' }"

    input:
    tuple val(trait_meta), val(strata), path(sumstats_files, stageAs: 'in/*')
    val se_source      // model (METAL's STDERR scheme, the default here) | p

    output:
    tuple val(trait_meta), path("${prefix}.POOLED.ivw_descriptive.sumstats.gz"), emit: meta_results
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${trait_meta.trait}.common_practice"
    def st_list = strata instanceof List ? strata : [strata]
    def ss_list = sumstats_files instanceof List ? sumstats_files : [sumstats_files]
    def stage = [ss_list, st_list].transpose().collect { f, s -> "ln -sf \$(readlink -f ${f}) strata/${s}.sumstats.gz" }.join('\n    ')
    def strata_csv = st_list.join(',')
    def threads = task.cpus
    """
    mkdir -p strata
    ${stage}

    meta_analyze_strata.R \\
        --input_dir strata \\
        --strata ${strata_csv} \\
        --method fixed \\
        --se_source ${se_source} \\
        --min_strata 2 \\
        --output ${prefix}.POOLED.ivw_descriptive.sumstats.gz \\
        --threads ${threads}

    cat <<-END_VERSIONS > versions.yml
    "COMMON_PRACTICE_META":
        meta_analyze_strata: "1.0.0"
    END_VERSIONS
    """
}
