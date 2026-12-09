/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONAL_ANNOT SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    'magma'   : SNP -> gene annotation, gene-level test (gene-set test not bundled: logged)
    'annovar' : variant annotation (ANNOVAR table_annovar.pl)
    Input: the FULL per-variant summary statistics (ID CHR POS alleles P N), one table per
    GWAS (main.nf: the per-stratum GWAS, plus the Tractor-GENESIS tables when run_tractor):
    never the MR-MEGA output (no per-variant alleles / single-df P) nor the suggestive-only
    filtered file. Every tool's own output is published as written (unfiltered).
    OPEN OWNER DECISION: the P column MAGMA takes from a Tractor-GENESIS / POOLED table
    (params.magma_p_col; P_JOINT is the multi-df joint test, uncorrected for binary traits).
    With run_tractor and 'magma' on, the launch check asks for it; magma_inputs.R refuses
    such a table without it. Standard single-P tables keep their own P.
    FUMA, LAVA, FLAMES and cell-type enrichment are not bundled: listing them in
    annotation_tools raises an error.
    A missing reference stops the run at launch with ONE message that lists every missing
    parameter and the file it expects (lib/FollowupInputs.groovy functionalAnnotMissing).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MAGMA_ANNOTATE      } from '../../modules/local/magma_annotate'
include { FUNCTIONAL_SUMMARY  } from '../../modules/local/magma_annotate'
include { MAGMA_GENE          } from '../../modules/local/magma_gene'
include { ANNOVAR_ANNOTATE    } from '../../modules/local/enhanced_annotation'

workflow FUNCTIONAL_ANNOT {
    take:
    ch_gwas_results       // channel: [ meta, FULL per-variant sumstats ]
    annotation_tools      // list
    magma_geneset         // file or [] (gene-set analysis not bundled as a process yet; logged)
    magma_annotation      // file: MAGMA gene.loc
    lava_partition        // file or [] (LAVA not bundled)
    cell_type_analysis    // boolean (not bundled)
    cell_type_datasets    // file or []

    main:
    ch_versions = Channel.empty()
    ch_results = Channel.empty()

    def tools = annotation_tools.collect { it.toString().trim() }.findAll { it }
    def supported = ['magma', 'annovar']
    def unknown = tools.findAll { !(it in supported) }
    if (unknown) error "annotation_tools contains ${unknown}: only ${supported} are bundled."
    if (cell_type_analysis) log.warn "cell_type_analysis = true: cell-type enrichment is not bundled; skipped."
    if (lava_partition) log.warn "lava_partition given but LAVA is not bundled; skipped."

    def missing = FollowupInputs.functionalAnnotMissing(tools, params)
    if (missing) {
        error "functional_annotation = true with annotation_tools = '${tools.join(',')}', but these parameters are not set:\n" +
              missing.join('\n') +
              "\nSet them, or remove the tool from annotation_tools, or set functional_annotation = false."
    }

    // ------------------------------------------------------------------
    // MAGMA: N from the table's N column (per variant), else meta.n / params.magma_n; no default
    // ------------------------------------------------------------------
    if ('magma' in tools) {
        def magma_window = params.magma_window ?: '35,10'
        MAGMA_ANNOTATE(
            ch_gwas_results,
            magma_annotation,
            magma_window,
            params.magma_n ? params.magma_n.toString() : ''
        )
        ch_versions = ch_versions.mix(MAGMA_ANNOTATE.out.versions)

        MAGMA_GENE(MAGMA_ANNOTATE.out.annotated, file(params.magma_reference))
        ch_results = ch_results.mix(MAGMA_GENE.out.genes.map { meta, f -> [meta + [tool: 'magma_gene'], f] })
        ch_versions = ch_versions.mix(MAGMA_GENE.out.versions)

        if (magma_geneset) log.warn "magma_geneset given: gene-set analysis process is not bundled yet; run 'magma --gene-results <prefix>.genes.raw --set-annot <geneset>' on the .genes.raw outputs."
    }

    // ------------------------------------------------------------------
    // ANNOVAR: databases from annovar_protocols / annovar_operations (never guessed here)
    // ------------------------------------------------------------------
    if ('annovar' in tools) {
        def build = (params.genome_build ?: 'GRCh38') == 'GRCh37' ? 'hg19' : 'hg38'
        ANNOVAR_ANNOTATE(
            ch_gwas_results,
            file(params.annovar_db),
            build,
            params.annovar_protocols.toString(),
            params.annovar_operations.toString()
        )
        ch_results = ch_results.mix(ANNOVAR_ANNOTATE.out.annotated.map { meta, f -> [meta + [tool: 'annovar'], f] })
        ch_versions = ch_versions.mix(ANNOVAR_ANNOTATE.out.versions)
    }

    FUNCTIONAL_SUMMARY(ch_results.map { m, f -> f }.collect().ifEmpty([]))
    ch_versions = ch_versions.mix(FUNCTIONAL_SUMMARY.out.versions)

    emit:
    annotation_results = ch_results                        // channel: [ meta(tool), results ]
    summary            = FUNCTIONAL_SUMMARY.out.summary    // channel: [ functional_summary.tsv ]
    versions           = ch_versions
}
