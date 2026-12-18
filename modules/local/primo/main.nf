// PRIMO: joint analysis of a GWAS and several molecular QTL studies from summary statistics, giving each variant the
// posterior probability of every association pattern (which of the studies it is associated with).
//   Gleason KJ, Yang F, Pierce BL, He X, Chen LS. Genome Biol 2020;21:236. PMID 32912334, doi:10.1186/s13059-020-02125-w
//   R package Primo 0.2.1, github.com/kjgleason/Primo (GPL-3), wrapped by bin/run_primo.R.
//
// Every posterior this process publishes is computed by the Primo package (Primo_tstat / Primo_pval, and
// Primo_conditional when an LD matrix and lead SNPs are given). FAIL CLOSED: when Primo, lcmix or limma is not
// installed in the task's environment, run_primo.R exits 1 and writes nothing, so the task fails. The stub block
// (nextflow -stub) writes header-only files to check the wiring; they are never results.
//
// Input: one aligned table per run (SNP, CHR, POS, <study>.BETA/<study>.SE or <study>.P; all studies on the same
// effect allele; the GWAS study first in meta.studies). The QTL studies should match the GWAS stratum's ancestry
// (SELECT_QTL_BY_ANCESTRY); meta.study_ancestry lets run_primo.R label any that do not. Not wired into a subworkflow
// yet: see docs/methods/PRIMO.md.
//
// meta: id, studies (list, GWAS first), mode ('tstat' | 'pval'), dfs (list, tstat only), alt_props (list, or
//       'estimate'), gwas_ancestry, study_ancestry ('<study>:<anc>,...'), all optional except id and studies.
// gamma / ld / lead_snps: [] when not given.

process PRIMO {
    tag "${meta.id}"
    label 'process_medium'

    conda (params.primo_conda ?: "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(aligned), path(gamma, stageAs: 'gamma/*'), path(ld, stageAs: 'ld/*'), path(lead_snps, stageAs: 'leads/*')

    output:
    tuple val(meta), path("${prefix}.primo.tsv"),         emit: results
    tuple val(meta), path("${prefix}.primo.pis.tsv"),     emit: pis
    tuple val(meta), path("${prefix}.primo.params.tsv"),  emit: params
    tuple val(meta), path("${prefix}.primo.summary.tsv"), emit: summary
    tuple val(meta), path("${prefix}.primo.log"),         emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def mode = meta.mode ?: params.primo_mode
    def studies = meta.studies instanceof List ? meta.studies.join(',') : "${meta.studies}"
    def alt = meta.alt_props instanceof List ? meta.alt_props.join(',') : "${meta.alt_props ?: params.primo_alt_props}"
    def dfs = meta.dfs ? "--dfs ${meta.dfs instanceof List ? meta.dfs.join(',') : meta.dfs}" : ''
    def floor = params.primo_alt_prop_floor ? "--alt-prop-floor ${params.primo_alt_prop_floor}" : ''
    def gam = gamma ? "--gamma ${gamma}" : ''
    def cond = (ld && lead_snps) ? "--ld ${ld} --lead-snps ${lead_snps} --ld-r2-thresh ${params.primo_ld_r2_thresh}" : ''
    if ((ld && !lead_snps) || (!ld && lead_snps)) error "PRIMO ${prefix}: the LD matrix and the lead-SNP list go together"
    def anc = (meta.gwas_ancestry ? "--gwas-ancestry '${meta.gwas_ancestry}' " : '') + (meta.study_ancestry ? "--study-ancestry '${meta.study_ancestry}'" : '')
    def drop = params.primo_drop_incomplete ? '--drop-incomplete' : ''
    """
    run_primo.R \\
        --input ${aligned} --studies '${studies}' --mode ${mode} ${dfs} \\
        --alt-props '${alt}' ${floor} ${gam} ${cond} ${anc} ${drop} \\
        --pp-thresh ${params.primo_pp_thresh} --fdr-thresh ${params.primo_fdr_thresh} \\
        --out ${prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        Primo: \$(Rscript -e 'cat(as.character(packageVersion("Primo")))')
        limma: \$(Rscript -e 'cat(as.character(packageVersion("limma")))')
        lcmix: \$(Rscript -e 'cat(as.character(packageVersion("lcmix")))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'SNP\\tCHR\\tPOS\\ttop_pattern\\ttop_pp\\tpp_gwas_and_any_qtl\\tconditional_pattern\\tconditional_status\\n' > ${prefix}.primo.tsv
    printf 'pattern\\tpi\\n' > ${prefix}.primo.pis.tsv
    printf 'study\\trole\\talt_prop\\talt_prop_source\\tancestry\\tancestry_match\\tgamma_source\\n' > ${prefix}.primo.params.tsv
    printf 'metric\\tvalue\\n' > ${prefix}.primo.summary.tsv
    echo 'stub: no Primo run' > ${prefix}.primo.log
    printf '"${task.process}":\\n    Primo: stub\\n' > versions.yml
    """
}
