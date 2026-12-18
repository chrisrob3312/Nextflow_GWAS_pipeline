// OPERA: multi-omics association of molecular exposures (QTL datasets) with a GWAS trait
// (Wu et al. 2023, Cell Genomics 3:100344, PMID 37601976; program: github.com/wuyangf7/OPERA).
//
// Every number these processes publish is computed by the OPERA program itself. bin/opera_tools.py writes
// OPERA's inputs (a BESD per QTL dataset, the GWAS as a GCTA-COJO .ma file), runs OPERA's two stages as its
// README gives them (stage 1 --estimate-pi; stage 2 per chromosome with --prior-pi-file / --prior-var-file,
// --print-smr-res, --print-combo-ppa-res) and parses OPERA's own output files. Nothing here computes a
// posterior. (Until 18 Dec 2026 this file named a container that does not exist and, without OPERA, wrote a
// "marginal_ppa" of 1 - min(1, P * x): that number was made up and is gone.)
//
// FAIL CLOSED: the container is containers/opera/Dockerfile (the official opera_Linux binary; the zip and the
// binary are both pinned by sha256), named by params.opera_container. When the binary is not found, or OPERA
// does not write a file it must write, opera_tools.py exits non-zero and the task fails; no result is written.
// The stub blocks (nextflow -stub) write header-only files so the wiring can be checked without OPERA; they
// are never results.
//
// LD: --bfile must be an LD reference of the GWAS stratum's own ancestry (the subworkflow joins it by ancestry
// and stops when a stratum has none). OPERA is not run on a multi-ancestry (meta / POOLED) GWAS: one LD
// reference cannot describe it. See docs/methods/OPERA_QTL.md.

process OPERA_MAKE_BESD {
    tag "${meta.stratum}:${meta.dataset}:${meta.qtl_type}"
    label 'process_low'

    container "${params.opera_container}"

    // qtl: one dataset's standardised table (PREPARE_QTL_DATA); ld_bim: the stratum's LD reference .bim
    // (QTL variant IDs are renamed to its IDs); gene_pos: gene, chr, bp[, strand] ([] when the table has them)
    input:
    tuple val(meta), path(qtl), path(ld_bim, stageAs: 'ld/*'), path(gene_pos, stageAs: 'gene_pos/*')

    output:
    tuple val(meta), path("${prefix}.besd"), path("${prefix}.esi"), path("${prefix}.epi"), path("${prefix}.probe_map.tsv"), emit: besd
    tuple val(meta), path("${prefix}.make_query.log"), emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.stratum}.${meta.dataset}.${meta.qtl_type}"
    def gp = gene_pos ? "--gene-pos ${gene_pos}" : ''
    """
    opera_tools.py make-query \\
        --qtl ${qtl} --dataset '${meta.dataset}' --qtl-type '${meta.qtl_type}' \\
        --bim ${ld_bim} ${gp} \\
        --out ${prefix}.query.txt --probe-map ${prefix}.probe_map.tsv --log ${prefix}.make_query.log
    opera_tools.py make-besd --query ${prefix}.query.txt --out ${prefix} --log ${prefix}.make_query.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        opera_binary_sha256: \$(sha256sum "\$(command -v "\${OPERA_BIN:-opera}")" | cut -d' ' -f1)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.stratum}.${meta.dataset}.${meta.qtl_type}"
    """
    touch ${prefix}.besd ${prefix}.esi ${prefix}.epi ${prefix}.make_query.log
    printf 'probe_id\\tdataset\\tqtl_type\\tgene\\n' > ${prefix}.probe_map.tsv
    printf '"${task.process}":\\n    opera_binary_sha256: stub\\n' > versions.yml
    """
}

process OPERA_RUN {
    tag "${meta.id ?: meta.trait} - ${meta.ancestry}"
    label 'process_high'

    container "${params.opera_container}"

    // exposures: one [besd_prefix, dataset, qtl_type] per BESD; besd_files / probe_maps: those BESDs' files;
    // ld_files: the stratum's LD reference .bed/.bim/.fam
    input:
    tuple val(meta), path(gwas), val(exposures), path(besd_files, stageAs: 'besd/*'), path(probe_maps, stageAs: 'besd/*'), path(ld_files, stageAs: 'ld/*')
    val gwas_n

    output:
    tuple val(meta), path("${prefix}.opera.tsv"),           emit: opera
    tuple val(meta), path("${prefix}.opera.combo.tsv"),     emit: combo
    tuple val(meta), path("${prefix}.opera.smr.tsv"),       emit: smr
    tuple val(meta), path("${prefix}.opera.priors.tsv"),    emit: priors
    tuple val(meta), path("${prefix}.opera.exposures.tsv"), emit: exposures
    tuple val(meta), path("${prefix}.opera.log"),           emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // the prefix has COLOC_RUN's shape (<id>.<stratum>.<trait>): COLOC_COMBINE reads the stratum from it
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.ancestry}.${meta.trait}"
    def bed = (ld_files instanceof List ? ld_files : [ld_files]).find { it.name.endsWith('.bed') }
    if (!bed) error "OPERA_RUN ${prefix}: no .bed among the LD reference files ${ld_files}"
    def bfile = "ld/${bed.baseName}"
    def n = meta.n ?: gwas_n
    def n_arg = (n != null && "${n}" != 'null') ? "--n ${n}" : ''
    def exp_rows = exposures.collect { p, d, t -> "besd/${p}\\t${d}\\t${t}\\tbesd/${p}.probe_map.tsv\\n" }.join('')
    """
    printf 'besd_prefix\\tdataset\\tqtl_type\\tprobe_map\\n${exp_rows}' > exposures.tsv

    opera_tools.py make-ma --gwas ${gwas} --bim ${bfile}.bim --out ${prefix}.gwas.ma ${n_arg} --log ${prefix}.make_ma.log
    opera_tools.py run \\
        --exposures exposures.tsv \\
        --gwas-ma ${prefix}.gwas.ma \\
        --bfile ${bfile} \\
        --thresh-ppa ${params.opera_thresh_ppa} \\
        --thresh-heidi ${params.opera_thresh_heidi} \\
        --threads ${task.cpus} \\
        --out ${prefix}
    cat ${prefix}.make_ma.log >> ${prefix}.opera.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        opera_binary_sha256: \$(sha256sum "\$(command -v "\${OPERA_BIN:-opera}")" | cut -d' ' -f1)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.ancestry}.${meta.trait}"
    """
    printf 'chr\\tgwas_snp\\tgwas_bp\\tn_exposures\\tgene\\tqtl_type\\tdataset\\tprobe_ids\\tprobe_bp\\tppa\\tp_heidi\\tsource\\treported_by_opera\\tthresholds\\n' > ${prefix}.opera.tsv
    printf 'chr\\tgwas_snp\\tgwas_bp\\tcombination\\tn_exposures\\tdataset\\tqtl_type\\tgene\\tprobe_ids\\tppa\\tp_heidi\\n' > ${prefix}.opera.combo.tsv
    printf 'probeID\\tdataset\\tqtl_type\\tgene\\tsmr_beta\\tsmr_se\\tsmr_p\\tp_HEIDI\\n' > ${prefix}.opera.smr.tsv
    printf 'parameter\\tindex\\tpattern\\tmean\\tsd\\n' > ${prefix}.opera.priors.tsv
    printf 'besd_prefix\\tdataset\\tqtl_type\\tprobe_map\\n' > ${prefix}.opera.exposures.tsv
    echo 'stub run: OPERA was not run' > ${prefix}.opera.log
    printf '"${task.process}":\\n    opera_binary_sha256: stub\\n' > versions.yml
    """
}

process OPERA_VISUALIZE {
    tag "${meta.id ?: meta.trait} - ${meta.ancestry}"
    label 'process_low'

    conda "conda-forge::r-ggplot2 conda-forge::r-data.table"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/r-ggplot2:3.4.4' :
        'quay.io/biocontainers/r-ggplot2:3.4.4' }"

    input:
    tuple val(meta), path(opera_tsv)

    output:
    tuple val(meta), path("${prefix}.opera_summary.pdf"), emit: summary_plot
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id ?: meta.trait}.${meta.ancestry}.${meta.trait}"
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
    # opera.tsv: the associations OPERA itself reported (PPA >= --thresh-ppa and p_HEIDI >= --thresh-heidi)
    d <- fread("${opera_tsv}")
    pdf("${prefix}.opera_summary.pdf", width = 9, height = 6)
    if (nrow(d) == 0) {
        plot.new(); text(0.5, 0.5, "OPERA reported no association at its PPA / HEIDI thresholds")
    } else {
        d[, label := paste0(gene, " (", qtl_type, ")")]
        d <- d[order(-ppa)][seq_len(min(.N, 40))]
        print(ggplot(d, aes(x = reorder(label, ppa), y = ppa, fill = factor(n_exposures))) +
              geom_col() + coord_flip() +
              labs(x = NULL, y = "PPA (computed by OPERA)", fill = "exposures",
                   title = "Associations OPERA reported (top 40 by PPA)") +
              theme_minimal())
    }
    invisible(dev.off())
    writeLines(c('"${task.process}":', paste0('    ggplot2: "', as.character(packageVersion("ggplot2")), '"')), "versions.yml")
    """
}
