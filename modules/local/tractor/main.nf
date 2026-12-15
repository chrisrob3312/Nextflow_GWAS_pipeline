// Local ancestry -> Tractor inputs
//
//   LAI_FLARE_TO_MSP        FLARE .anc.vcf.gz -> RFMix v2 .msp.tsv (bin/flare_to_msp.py)
//                           only when local_ancestry_format = 'flare'
//   TRACTOR_EXTRACT_TRACTS  phased VCF + MSP -> <id>.hapcount.<LABEL>.txt.gz and
//                           <id>.dosage.<LABEL>.txt.gz per ancestry (bin/extract_tractor_tracts.py),
//                           header CHROM POS ID REF ALT <IIDs>: the names and layout the SLURM
//                           route (bin/la_to_tractor.sh, CP-16) writes and bin/tractor_io.R reads.
//                           Read by TRACTOR_GENESIS and PRS_LA_PARTIAL
//
// RFMix v2 is the default local-ancestry format; FLARE is converted so the rest
// of the pipeline never sees two formats. Both scripts are covered by
// tests/test_tractor_tools.py.

process LAI_FLARE_TO_MSP {
    tag "${meta.id}"
    label 'process_low'

    conda "conda-forge::python=3.11 conda-forge::numpy"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/tractor:latest' :
        'your-registry/tractor:latest' }"

    input:
    tuple val(meta), path(flare_vcf)
    path genetic_map        // optional PLINK .map / HapMap map for cM positions, or []

    output:
    tuple val(meta), path("${prefix}.*.msp.tsv"), emit: msp
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def map_arg = genetic_map ? "--genetic-map ${genetic_map}" : ''
    def rename  = params.flare_label_rename ? "--rename ${params.flare_label_rename}" : ''
    """
    flare_to_msp.py \\
        --flare-vcf ${flare_vcf} \\
        --output-prefix ${prefix} \\
        ${map_arg} ${rename}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flare_to_msp: "1.0.0"
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}

process TRACTOR_EXTRACT_TRACTS {
    tag "$meta.id"
    label 'process_medium'

    conda "conda-forge::python=3.11 conda-forge::numpy"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://your-registry/tractor:latest' :
        'your-registry/tractor:latest' }"

    input:
    tuple val(meta), path(vcf), path(local_ancestry_msp)   // phased VCF for the group; one or more MSP files
    val ancestral_pops                                      // fallback when meta.tractor_pops is absent

    output:
    tuple val(meta), path("${prefix}.dosage.*.txt.gz"),   emit: ancestry_dosages
    tuple val(meta), path("${prefix}.hapcount.*.txt.gz"), emit: haplotype_counts
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def pops = meta.tractor_pops ?: ancestral_pops
    def msps = local_ancestry_msp instanceof List ? local_ancestry_msp : [local_ancestry_msp]
    """
    # One MSP per chromosome (RFMix convention): extract per MSP, then concatenate per ancestry.
    # process.shell has pipefail: the header is read under '|| true', as head closing the pipe
    # early would otherwise end the task with SIGPIPE (exit 141) on any real-size part file.
    i=0
    for msp in ${msps.join(' ')}; do
        i=\$((i+1))
        extract_tractor_tracts.py \\
            --vcf ${vcf} \\
            --msp \$msp \\
            --populations ${pops} \\
            --output-prefix part\${i} \\
            $args
    done
    for anc in \$(echo ${pops} | tr ',' ' '); do
        for kind in dosage hapcount; do
            hdr=\$(gzip -cd part1.\${kind}.\${anc}.txt.gz | head -n 1 || true)
            [[ -n "\$hdr" ]] || { echo "ERROR: part1.\${kind}.\${anc}.txt.gz has no header line" >&2; exit 1; }
            { printf '%s\\n' "\$hdr"
              for f in part*.\${kind}.\${anc}.txt.gz; do gzip -cd \$f | tail -n +2; done | sort -k1,1V -k2,2n -s; } \\
              | gzip -c > ${prefix}.\${kind}.\${anc}.txt.gz
        done
    done
    rm -f part*.txt.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        extract_tractor_tracts: "1.0.0"
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
