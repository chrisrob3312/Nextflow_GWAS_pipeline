// ============================================================================
// MultiSuSiE multi-ancestry fine-mapping (Rossen et al. 2026, Nat Genet 58:67-76; docs/methods/MULTISUSIE.md)
// ============================================================================
// The Nextflow route of slurm/submit_multisusie.sh: the same scripts, the same settings (params.multisusie_*, the
// SLURM route's MSUS_* switches, with the same defaults: tests/test_multisusie.sh compares them). Per trait, the
// strata are its Tractor-GENESIS analyses (meta.ancestry: AAC, LATINO, ...), each with its table, its null model
// (TRACTOR_GENESIS keeps <prefix>.null_model.rds when this method is selected) and the VCF its dosages came from
// (PLINK_TO_VCF), so the in-sample LD is computed on exactly the samples each stratum tested.
//   MULTISUSIE_PLAN    bin/multisusie_inputs.R (per stratum: the tested samples, N, events, varY, covariates; a
//                      survival stratum with fewer than multisusie_mac_min events left out) and
//                      bin/multisusie_windows.py on the strata left (the hits, the 3 Mb windows every 1 Mb, each window's
//                      slices; fewer than two strata left: an empty plan, INFO 'not fine-mapped', nothing fitted)
//   MULTISUSIE_FIT     bin/run_multisusie.py on one window (one task per window): the in-sample LD of each stratum
//                      (bcftools) and MultiSuSiE
//   MULTISUSIE_MERGE   bin/multisusie_merge.py: one PIP per variant (the central-1 Mb rule), then the QC gate
//                      (bin/qc_gate.sh, the SLURM route's QC_REQUIRE_MULTISUSIE): a window that did not converge stops
//                      the run here, after the outputs are written in the task's directory; params.multisusie_gate_override
//                      (QC_GATE_OVERRIDE, e.g. 'multisusie_converged') proceeds, and the override is recorded in qc/
// Each task files its QC verdicts under qc/ (GWAS_QC_DIR); the merge gathers them. One conda environment for the
// three (environment.yml beside this file: R, Python, bcftools and MultiSuSiE at the commit pinned in
// envs/gwas-py.yml); no image is published for it ('your-registry/multisusie' is a placeholder, as for the other
// local modules).
// tests/test_multisusie.sh runs these three script blocks (tests/nf_script_extract.py) on its toy and compares the
// PIPs with the SLURM route's.

process MULTISUSIE_PLAN {
    tag "$trait_meta.trait"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/multisusie:latest' :
        'your-registry/multisusie:latest' }"

    input:
    tuple val(trait_meta), val(strata), path(sumstats, stageAs: 'ss/*'), path(null_models, stageAs: 'nm*/*')

    output:
    tuple val(trait_meta), path("plan/windows.tsv"), path("plan/inputs"), path("plan/windows"), emit: plan
    tuple val(trait_meta), path("plan/hits.tsv"),                                                emit: hits
    tuple val(trait_meta), path("qc"),                                                           emit: qc
    path "versions.yml",                                                                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def trait      = trait_meta.trait
    def ss_list    = sumstats instanceof List ? sumstats : [sumstats]
    def nm_list    = null_models instanceof List ? null_models : [null_models]
    // each stratum's table and null model where the scripts read them: gwas/<S>.sumstats.gz, gwas/<S>/null_model.rds
    def stage      = [strata, ss_list, nm_list].transpose().collect { s, t, n ->
        "mkdir -p gwas/${s} && ln -sf \$(readlink -f ${t}) gwas/${s}.sumstats.gz && ln -sf \$(readlink -f ${n}) gwas/${s}/null_model.rds" }.join('\n    ')
    def strata_csv = strata.join(',')
    def hit_p      = params.multisusie_hit_p
    def maf        = params.multisusie_maf
    def window_mb  = params.multisusie_window_mb
    def step_mb    = params.multisusie_step_mb
    def exclude    = params.multisusie_exclude
    def mac_min    = params.multisusie_mac_min
    """
    set -euo pipefail
    ${stage}
    export GWAS_QC_DIR=qc
    mkdir -p qc plan/windows
    multisusie_inputs.R --trait ${trait} --strata ${strata_csv} --gwas_dir gwas --out_dir plan/inputs --mac_min ${mac_min}
    # the strata left after the events floor (inputs.R leaves out a survival stratum with fewer events than mac_min)
    awk -F'\\t' 'NR == 1 {for (k = 1; k <= NF; k++) if (\$k == "STRATUM") f = 1; exit} END {exit !f}' plan/inputs/strata.tsv
    kept=\$(awk -F'\\t' 'NR == 1 {for (k = 1; k <= NF; k++) if (\$k == "STRATUM") c = k; next} {print \$c}' plan/inputs/strata.tsv | paste -sd, -)
    multisusie_windows.py --trait ${trait} --strata "\$kept" --gwas_dir gwas --meta compute \\
        --hit_p ${hit_p} --maf ${maf} --window_mb ${window_mb} --step_mb ${step_mb} --exclude '${exclude}' --out_dir plan

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'cat(R.version\$major, R.version\$minor, sep = ".")')
        data.table: \$(Rscript -e 'cat(as.character(packageVersion("data.table")))')
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """
}

process MULTISUSIE_FIT {
    tag "$trait_meta.trait $window_id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/multisusie:latest' :
        'your-registry/multisusie:latest' }"

    input:
    tuple val(trait_meta), val(window_id), path(windows_tsv), path(inputs, stageAs: 'inputs'), path(slices, stageAs: 'slices'), val(strata), path(vcfs, stageAs: 'vcf*/*'), path(tbis, stageAs: 'idx*/*')

    output:
    tuple val(trait_meta), val(window_id), path("${window_id}"), path("qc"), emit: window
    path "versions.yml",                                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def trait     = trait_meta.trait
    def vcf_list  = vcfs instanceof List ? vcfs : [vcfs]
    def tbi_list  = tbis instanceof List ? tbis : [tbis]
    // each stratum's VCF and its index (.tbi or .csi) under one name (geno/<S>.vcf.gz), whatever the upstream files were called
    def stage     = [strata, vcf_list, tbi_list].transpose().collect { s, v, t ->
        def ext = t.toString().endsWith('.csi') ? 'csi' : 'tbi'
        "ln -sf \$(readlink -f ${v}) geno/${s}.vcf.gz && ln -sf \$(readlink -f ${t}) geno/${s}.vcf.gz.${ext}" }.join('\n    ')
    def geno_args = strata.collect { s -> "--geno_stratum ${s}=geno/${s}.vcf.gz" }.join(' ')
    def maf       = params.multisusie_maf
    def mac_min   = params.multisusie_mac_min
    def L         = params.multisusie_L
    def rho       = params.multisusie_rho
    def coverage  = params.multisusie_coverage
    def purity    = params.multisusie_purity_flag
    def resid     = params.multisusie_residual_variance
    def surv_n    = params.multisusie_survival_n
    // the memory pre-check of run_multisusie.py: the task's own memory (none set: not checked)
    def mem_arg   = task.memory ? "--mem_limit ${task.memory.toMega()}M" : ''
    def max_iter  = params.multisusie_max_iter
    def threads   = task.cpus
    """
    set -euo pipefail
    mkdir -p geno qc
    ${stage}
    export GWAS_QC_DIR=qc NUMBA_NUM_THREADS=${threads} OMP_NUM_THREADS=${threads} OPENBLAS_NUM_THREADS=${threads} MKL_NUM_THREADS=${threads}
    # numba's compile cache in the task directory, not beside the package (a shared, read-only env refuses it)
    export NUMBA_CACHE_DIR="\$PWD/numba_cache"
    mkdir -p "\$NUMBA_CACHE_DIR"
    run_multisusie.py --trait ${trait} --windows ${windows_tsv} --window_id ${window_id} --slices_dir slices/${window_id} \\
        --inputs inputs/strata.tsv ${geno_args} --bcftools "\$(command -v bcftools)" --out_dir ${window_id} \\
        --maf ${maf} --mac_min ${mac_min} --L ${L} --rho ${rho} --coverage ${coverage} --purity_flag ${purity} \\
        --residual_variance ${resid} --survival_n ${surv_n} --max_iter ${max_iter} ${mem_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        MultiSuSiE: \$(grep -m1 -o 'package commit [0-9a-f]*' ${window_id}/pip.tsv | cut -d' ' -f3)
        numba: \$(python3 -c 'import numba; print(numba.__version__)')
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """
}

process MULTISUSIE_MERGE {
    tag "$trait_meta.trait"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/multisusie:latest' :
        'your-registry/multisusie:latest' }"

    input:
    tuple val(trait_meta), path(windows_tsv), path(plan_qc, stageAs: 'qc_plan/*'), path(fitted, stageAs: 'fitted/*'), path(fit_qc, stageAs: 'qc_fit*/*')

    output:
    tuple val(trait_meta), path("${prefix}.multisusie.pip.tsv.gz"),            emit: results
    tuple val(trait_meta), path("${prefix}.multisusie.credible_sets.tsv"),     emit: credible_sets_annotated
    tuple val(trait_meta), path("${prefix}.multisusie.credible_sets.flat.tsv"), emit: credible_sets
    tuple val(trait_meta), path("qc"),                                         emit: qc
    path "versions.yml",                                                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${trait_meta.trait}"
    def trait    = trait_meta.trait
    def override = params.multisusie_gate_override ?: ''
    """
    set -euo pipefail
    shopt -s nullglob
    mkdir -p fitted qc/assertions.d merged
    # the plan's and every window's verdicts, in one QC directory (the tags differ: <trait>, <trait>.<window>)
    for f in qc_plan/*/assertions.d/*.tsv qc_fit*/*/assertions.d/*.tsv; do cp "\$f" qc/assertions.d/; done
    export GWAS_QC_DIR=qc
    multisusie_merge.py --trait ${trait} --windows ${windows_tsv} --windows_dir fitted --out_dir merged
    mv merged/pip.tsv.gz ${prefix}.multisusie.pip.tsv.gz
    mv merged/credible_sets.tsv ${prefix}.multisusie.credible_sets.tsv
    # CREDIBLE_SETS (subworkflows/fine_mapping) reads plain tables: the same rows without the '##' lines
    grep -v '^##' ${prefix}.multisusie.credible_sets.tsv > ${prefix}.multisusie.credible_sets.flat.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS

    # the QC gate of the SLURM route's merge job (QC_REQUIRE_MULTISUSIE): a missing or failed verdict stops here
    QC_GATE_OVERRIDE='${override}' qc_gate.sh --require multisusie_inputs,multisusie_windows,multisusie_converged,multisusie_merge --dir qc
    """
}
