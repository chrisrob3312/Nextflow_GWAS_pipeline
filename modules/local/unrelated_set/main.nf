// The survival traits' unrelated set of one analysis, and the model it implies (decisions GW-11, RL-1, RL-2, RL-4 and
// the auto switch, 1 Dec 2026): the same script and rules as the SLURM path's step 1a (bin/unrelated_set.R).
// Candidates: the analysis's samples (its .fam) that have a phenotype row (the PC-AiR step has left out the
// duplicates / MZ twins there); of each pair with PC-Relate kinship (scaleKin = 1) above survival_kin_thresh one is
// removed, the person with the most relatives first; ties: the lower call rate (the analysis's .bed), then the
// seeded random pick (survival_tie_seed), never the ID; no outcome is read. survival_relatedness auto: the primary
// model is Cox on the set when at most survival_removed_warn_share of the candidates leave it, else the frailty model
// on everyone with the GRM. TRACTOR_GENESIS, GxG and PRS validation read the decision table this writes.

process UNRELATED_SET {
    tag "${meta.group}"
    label 'process_low'

    conda "conda-forge::r-data.table conda-forge::r-optparse"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/gwas-r:latest' :
        'your-registry/gwas-r:latest' }"

    input:
    tuple val(meta), path(bed), path(bim), path(fam)   // meta.group: the analysis (AAC, LATINO, POOLED); its genotypes
    path phenotype                                      // the phenotype rows (PC-AiR's: duplicates already left out)
    path kinship                                        // PC-Relate kinship, scaleKin = 1 (not the GRM)
    val mode                                            // the survival traits' rule: auto | unrelated | none (frailty, spagrm)

    output:
    tuple val(meta), path("unrelated.counts.tsv"), path("unrelated.${meta.group}.kept.txt"), emit: decision
    path "unrelated.removed.tsv",                                                           emit: removed
    path "versions.yml",                                                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // the binary traits' decision beside the survival one (2 Dec 2026): params.binary_relatedness, none with grm
    def bin_mode  = params.binary_relatedness in ['auto', 'unrelated'] ? params.binary_relatedness : 'none'
    """
    # the analysis's members: its .fam IIDs that have a phenotype row (sample_id, else IID)
    awk -F'\\t' 'NR == FNR {split(\$0, f, /[ \\t]+/); fam[f[2]] = 1; next}
         FNR == 1 {for (i = 1; i <= NF; i++) if (\$i == "sample_id") c = i; if (!c) for (i = 1; i <= NF; i++) if (\$i == "IID") c = i; next}
         c && (\$c in fam) {print \$c}' ${fam} ${phenotype} > members.txt

    unrelated_set.R \\
        --kinship ${kinship} \\
        --mode ${mode} \\
        --binary_mode ${bin_mode} \\
        --analyses ${meta.group} \\
        --members members.txt \\
        --thresh ${params.survival_kin_thresh} \\
        --warn_share ${params.survival_removed_warn_share} \\
        --seed ${params.survival_tie_seed} \\
        --call_rate_bed ${bed.baseName} \\
        --out_prefix unrelated \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-data.table: \$(Rscript -e "cat(as.character(packageVersion('data.table')))")
    END_VERSIONS
    """
}
