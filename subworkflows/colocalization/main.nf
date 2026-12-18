/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COLOCALIZATION SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Runs the parallel multi-method colocalization (bin/run_colocalization.R:
    coloc.susie per QTL type | HyPrColoc across QTL types | SMR per QTL type)
    and, with params.run_opera, the OPERA program (modules/local/opera_multiomics)
    on BOTH (OPERA: ancestry-stratified GWAS only, see below):
      1. ancestry-stratified GWAS (population-specific regulation)
      2. meta-analysis / POOLED GWAS (power for shared causal variants)
    against the pooled QTL megaset (eQTL, sQTL, pQTL, mQTL, caQTL, hQTL),
    then builds a per-trait consensus and the shared-vs-divergent analysis.

    Aligned with the SLURM path (slurm/submit_full_pipeline.sh step 4), which
    calls the same script.

    9 Dec 2026: QTL datasets are no longer pooled across studies (POOL_QTL_DATASETS
    stacks them with a dataset label; each dataset x gene is its own coloc test).
    OPEN OWNER DECISIONS, left as they are here: which route (SLURM step 4 or this
    subworkflow) carries the follow-up; which effect column a Tractor / POOLED table
    gives coloc (run_colocalization.R stops on a table without BETA / SE, on purpose);
    the coloc trait type of a survival GWAS (COLOC_RUN logs it); HyPrColoc's
    --tier2_threshold (unset: HyPrColoc does not run, and the log says so).

    18 Dec 2026: ancestry matching. Each ancestry-stratified GWAS is tested only
    against the QTL datasets SELECT_QTL_BY_ANCESTRY picks for its stratum
    (bin/select_qtl_by_ancestry.py: the config's pooling_strategy, stratum_qtl_group,
    and the QTL samplesheet's ancestry column). A stratum with no QTL group or
    none of its datasets in the run stops the run (params.qtl_unmatched_stratum
    = 'fail'), or is left out of colocalization with a warning ('skip'). A
    meta / POOLED GWAS has no single ancestry: it is tested against every dataset.
    params.qtl_ancestry_matching = false turns matching off (every GWAS, every dataset).
    OPERA (params.run_opera) runs per ancestry-stratified GWAS with the stratum's
    own selected datasets and its own LD reference (ch_opera_ld, by ancestry); a
    stratum without one stops the run. OPERA is not run on a meta / POOLED GWAS.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PREPARE_QTL_DATA           } from '../../modules/local/prepare_qtl_data'
include { POOL_QTL_DATASETS          } from '../../modules/local/prepare_qtl_data'
include { SELECT_QTL_BY_ANCESTRY      } from '../../modules/local/prepare_qtl_data'
include { OPERA_MAKE_BESD            } from '../../modules/local/opera_multiomics'
include { OPERA_RUN                  } from '../../modules/local/opera_multiomics'
include { COLOC_RUN                  } from '../../modules/local/colocalization'
include { COLOC_COMBINE              } from '../../modules/local/colocalization'
include { COLOC_DIVERGENCE_ANALYSIS  } from '../../modules/local/coloc_divergence'
include { COLOC_ANCESTRY_HEATMAP     } from '../../modules/local/coloc_divergence'

workflow COLOCALIZATION {
    take:
    ch_ancestry_gwas   // channel: [ meta(trait, ancestry, binary), sumstats ]  ancestry-stratified (incl. Tractor-GENESIS)
    ch_meta_gwas       // channel: [ meta(trait), sumstats ]                    meta-analysis / POOLED
    ch_qtl_data        // channel: [ name, type, qtl_file ]
    ch_cohort_ld       // channel: [ meta, ld_rds ] cohort-specific LD, or empty
    gwas_n             // value: GWAS sample size (fallback when meta.n is absent)
    qtl_n              // value: QTL sample size
    p1                 // value: prior for trait association
    p2                 // value: prior for QTL association
    p12                // value: prior for colocalization
    ch_qtl_ancestry    // channel: [ name, ancestry ]  the ancestry each QTL study was done in ('' when not given)
    qtl_config         // value: QTL config YAML (pooling_strategy, stratum_qtl_group), or [] (no matching)
    ch_opera_ld        // channel: [ ancestry, [bed, bim, fam] ] LD reference per ancestry for OPERA, or empty
    opera_gene_pos     // value: gene position table for OPERA (gene, chr, bp[, strand]), or []

    main:
    ch_versions = Channel.empty()

    // ------------------------------------------------------------------
    // QTL megaset: standardize each source, stack by QTL type (each dataset kept apart)
    // ------------------------------------------------------------------
    PREPARE_QTL_DATA(ch_qtl_data)
    ch_versions = ch_versions.mix(PREPARE_QTL_DATA.out.versions)

    ch_qtl_by_type = PREPARE_QTL_DATA.out.standardized
        .map { name, type, qtl_file -> [type, name, qtl_file] }
        .groupTuple(by: 0)

    POOL_QTL_DATASETS(ch_qtl_by_type)
    ch_versions = ch_versions.mix(POOL_QTL_DATASETS.out.versions)

    // All pooled QTL types as ONE list -> every GWAS sees the whole megaset
    ch_qtl_megaset = POOL_QTL_DATASETS.out.pooled
        .toList()
        .map { rows -> [rows.collect { it[1] }, rows.collect { it[0] }] }   // [files, types]

    // ------------------------------------------------------------------
    // GWAS inputs: ancestry-stratified + meta, tagged
    // ------------------------------------------------------------------
    ch_gwas_all = ch_ancestry_gwas
        .map { meta, ss -> [meta + [analysis_type: 'ancestry_stratified'], ss] }
        .mix(ch_meta_gwas.map { meta, ss -> [meta + [analysis_type: 'meta_analysis', ancestry: meta.ancestry ?: 'META'], ss] })

    // ------------------------------------------------------------------
    // QTL datasets per ancestry stratum (SELECT_QTL_BY_ANCESTRY)
    // ------------------------------------------------------------------
    def matching = params.qtl_ancestry_matching && qtl_config
    if (params.qtl_ancestry_matching && !qtl_config)
        log.warn "COLOCALIZATION: params.qtl_ancestry_matching is set but there is no QTL config (params.qtl_config): " +
                 "every GWAS stratum is tested against every QTL dataset, whatever its ancestry"
    // Before any work: which strata ancestry inference can produce (the GrafAnc groups and the Latino strata)
    // have no QTL group in the config. With qtl_unmatched_stratum = 'fail' such a stratum, once it reaches
    // min_ancestry_n, stops the run at SELECT_QTL_BY_ANCESTRY, hours in; this says so at start. Same rule as
    // bin/select_qtl_by_ancestry.py. A QTL samplesheet ancestry column naming the stratum also covers it,
    // which cannot be seen here. Only a warning: which strata a cohort produces is known only from its data.
    if (matching && params.qtl_unmatched_stratum == 'fail') {
        def cfg = new org.yaml.snakeyaml.Yaml().load(file(qtl_config).text) ?: [:]
        def strategy = (cfg instanceof Map && cfg.pooling_strategy instanceof Map) ? cfg.pooling_strategy : [:]
        def groups = (cfg instanceof Map && cfg.stratum_qtl_group instanceof Map) ? cfg.stratum_qtl_group : [:]
        def possible = ['EUR', 'AFR', 'EAS', 'SAS', 'AMR', 'MID', 'AAC', 'AHI', 'HET', 'LAT1', 'LAT2', 'LATINO']
        def uncovered = possible.findAll { s ->
            def g = (strategy[s] instanceof Map) ? s : groups[s]
            !(g && strategy[g] instanceof Map) }
        if (uncovered)
            log.warn "COLOCALIZATION: the QTL config (${file(qtl_config).name}) has no QTL group for stratum(s) " +
                     "${uncovered.join(', ')}. With params.qtl_unmatched_stratum = 'fail', a GWAS stratum of one of them " +
                     "stops the run at SELECT_QTL_BY_ANCESTRY unless the QTL samplesheet's ancestry column names it. " +
                     "Map it in stratum_qtl_group, declare it in the samplesheet, or set qtl_unmatched_stratum = 'skip' " +
                     "(docs/methods/OPERA_QTL.md)"
    }
    if (params.run_opera && !matching)
        error "COLOCALIZATION: params.run_opera needs QTL ancestry matching (params.qtl_ancestry_matching and params.qtl_config): " +
              "OPERA runs each stratum with its own ancestry's QTL datasets and LD reference"

    // available datasets: name, QTL type, declared ancestry (QTL samplesheet), one TSV for the run
    ch_available = PREPARE_QTL_DATA.out.standardized
        .map { name, type, f -> [name, type] }
        .join(ch_qtl_ancestry, remainder: true)
        .filter { name, type, anc -> type != null }
        .collectFile(name: 'available_qtl_datasets.tsv', seed: 'dataset\tqtl_type\tancestry\n', sort: true) { name, type, anc ->
            "${name}\t${type}\t${anc ?: ''}\n" }

    ch_strata = ch_ancestry_gwas.map { meta, ss -> meta.ancestry }.filter { it }.unique()
    ch_selected = Channel.empty()
    if (matching) {
        SELECT_QTL_BY_ANCESTRY(
            ch_strata.combine(Channel.value(qtl_config)).combine(ch_available),
            params.qtl_unmatched_stratum
        )
        ch_versions = ch_versions.mix(SELECT_QTL_BY_ANCESTRY.out.versions)
        // a header-only table (--unmatched skip): the stratum is left out, with a warning
        ch_selected = SELECT_QTL_BY_ANCESTRY.out.selected
            .filter { stratum, sel ->
                def n = sel.readLines().size() - 1
                if (n < 1) log.warn "COLOCALIZATION: no QTL dataset matches stratum ${stratum} (params.qtl_unmatched_stratum = skip): it is not tested"
                n >= 1 }
    }
    // key '__all__' = every dataset (meta / POOLED GWAS, or matching off)
    ch_sel_keyed = ch_selected.mix(Channel.of(['__all__', []]))

    // Optional cohort LD keyed by ancestry (empty -> ABF instead of SuSiE)
    ch_ld_by_anc = ch_cohort_ld.map { meta, ld -> [meta.ancestry ?: 'ALL', ld] }
    ch_coloc_input = ch_gwas_all
        .map { meta, ss -> [meta.ancestry ?: 'ALL', meta, ss] }
        .combine(ch_ld_by_anc.ifEmpty { ['__none__', []] }, by: 0)
        .map { anc, meta, ss, ld -> [meta, ss, ld] }
        .mix(  // GWAS with no matching LD entry still run (ABF)
            ch_gwas_all.map { meta, ss -> [meta, ss, []] }
        )
        .unique { it[0] }
        .map { meta, ss, ld -> [(matching && meta.analysis_type == 'ancestry_stratified') ? meta.ancestry : '__all__', meta, ss, ld] }
        .combine(ch_sel_keyed, by: 0)
        .map { key, meta, ss, ld, sel -> [meta, ss, ld, sel] }
        .combine(ch_qtl_megaset)
        .map { meta, ss, ld, sel, qtl_files, qtl_types -> [meta, ss, qtl_files, qtl_types, ld, sel] }

    COLOC_RUN(ch_coloc_input, gwas_n, qtl_n, p1, p2, p12)
    ch_versions = ch_versions.mix(COLOC_RUN.out.versions)

    // ------------------------------------------------------------------
    // OPERA (the program) per ancestry-stratified GWAS: the stratum's own QTL datasets and LD reference
    // ------------------------------------------------------------------
    ch_opera = Channel.empty()
    if (params.run_opera) {
        // [stratum, ld_files]; a stratum without an LD reference stops the run (no silent fallback)
        ch_opera_ld_by_stratum = ch_strata
            .map { s -> [s] }
            .join(ch_opera_ld, remainder: true)     // [stratum, ld_files], ld_files null when the stratum has none
            .map { row ->
                def s = row[0]; def ld = row.size() > 1 ? row[1] : null
                if (!ld) error "OPERA: no LD reference for GWAS stratum ${s} in params.opera_ld_reference " +
                               "(OPERA needs an LD reference of the stratum's own ancestry); add one or set run_opera = false"
                [s, ld] }

        // one BESD per stratum x selected dataset
        ch_std_by_name = PREPARE_QTL_DATA.out.standardized.map { name, type, f -> [name, type, f] }
        ch_besd_input = ch_selected
            .flatMap { stratum, sel ->
                sel.splitCsv(header: true, sep: '\t').collect { r -> [r.dataset, stratum] } }
            .combine(ch_std_by_name, by: 0)                      // [dataset, stratum, type, file]
            .map { ds, stratum, type, f -> [stratum, ds, type, f] }
            .combine(ch_opera_ld_by_stratum, by: 0)              // [stratum, ds, type, f, ld_files]
            .map { stratum, ds, type, f, ld ->
                [[stratum: stratum, dataset: ds, qtl_type: type], f, ld.find { it.name.endsWith('.bim') }, opera_gene_pos ?: []] }
        OPERA_MAKE_BESD(ch_besd_input)
        ch_versions = ch_versions.mix(OPERA_MAKE_BESD.out.versions)

        ch_besd_by_stratum = OPERA_MAKE_BESD.out.besd
            .map { m, besd, esi, epi, pmap -> [m.stratum, [besd.baseName, m.dataset, m.qtl_type], [besd, esi, epi], pmap] }
            .groupTuple(by: 0)
            .map { s, exps, files, maps -> [s, exps, files.flatten(), maps] }

        ch_opera_input = ch_gwas_all
            .filter { meta, ss -> meta.analysis_type == 'ancestry_stratified' }
            .map { meta, ss -> [meta.ancestry, meta, ss] }
            .combine(ch_besd_by_stratum, by: 0)
            .combine(ch_opera_ld_by_stratum, by: 0)
            .map { s, meta, ss, exps, files, maps, ld -> [meta, ss, exps, files, maps, ld] }
        OPERA_RUN(ch_opera_input, gwas_n)
        ch_versions = ch_versions.mix(OPERA_RUN.out.versions)
        ch_opera = OPERA_RUN.out.opera
    }

    ch_all_results = COLOC_RUN.out.coloc_susie
        .mix(COLOC_RUN.out.hyprcoloc)
        .mix(COLOC_RUN.out.smr)
        .mix(ch_opera)

    // ------------------------------------------------------------------
    // Per-trait consensus across strata and methods
    // ------------------------------------------------------------------
    ch_by_trait = ch_all_results
        .map { meta, f -> [[trait: meta.trait], f] }
        .groupTuple(by: 0)

    COLOC_COMBINE(ch_by_trait)
    ch_versions = ch_versions.mix(COLOC_COMBINE.out.versions)

    // ------------------------------------------------------------------
    // Shared vs divergent (ancestry-stratified vs meta) on coloc.susie PP4
    // ------------------------------------------------------------------
    ch_cs_ancestry = COLOC_RUN.out.coloc_susie
        .filter { meta, f -> meta.analysis_type == 'ancestry_stratified' }
        .map { meta, f -> [meta.trait, f] }
        .groupTuple()
    ch_cs_meta = COLOC_RUN.out.coloc_susie
        .filter { meta, f -> meta.analysis_type == 'meta_analysis' }
        .map { meta, f -> [meta.trait, f] }

    ch_divergence_input = ch_cs_ancestry.join(ch_cs_meta)

    COLOC_DIVERGENCE_ANALYSIS(
        ch_divergence_input.map { it[1] },
        ch_divergence_input.map { it[2] },
        ch_divergence_input.map { it[0] },
        0.8
    )
    ch_versions = ch_versions.mix(COLOC_DIVERGENCE_ANALYSIS.out.versions)

    ch_heatmap_input = COLOC_RUN.out.coloc_susie.map { meta, f -> [meta.trait, f] }.groupTuple()
    COLOC_ANCESTRY_HEATMAP(
        ch_heatmap_input.map { trait, files -> files },
        ch_heatmap_input.map { trait, files -> trait }
    )
    ch_versions = ch_versions.mix(COLOC_ANCESTRY_HEATMAP.out.versions)

    emit:
    coloc_results      = ch_all_results                           // channel: [ meta, results ] (all methods)
    coloc_susie        = COLOC_RUN.out.coloc_susie                // channel: [ meta, coloc_susie.tsv ] (one row per dataset x gene tested)
    coloc_cs_pairs     = COLOC_RUN.out.coloc_cs_pairs             // channel: [ meta, raw coloc summary, every credible-set pair ]
    coloc_snp_pp       = COLOC_RUN.out.coloc_snp_pp               // channel: [ meta, raw per-SNP SNP.PP.H4 ]
    coloc_skipped      = COLOC_RUN.out.coloc_skipped              // channel: [ meta, genes not tested and why ]
    coloc_variant_match = COLOC_RUN.out.coloc_variant_match       // channel: [ meta, per-gene matched / flipped / dropped counts ]
    hyprcoloc          = COLOC_RUN.out.hyprcoloc                  // channel: [ meta, hyprcoloc.tsv ]
    smr                = COLOC_RUN.out.smr                        // channel: [ meta, smr.tsv ] (single-SNP SMR, no HEIDI)
    opera              = ch_opera                                 // channel: [ meta, opera.tsv ] (OPERA program; empty unless run_opera)
    qtl_selection      = ch_selected                              // channel: [ stratum, selected_qtl_datasets.tsv ]
    combined           = COLOC_COMBINE.out.combined               // channel: [ meta(trait), combined ]
    consensus          = COLOC_COMBINE.out.consensus              // channel: [ meta(trait), consensus ]
    method_comparison  = COLOC_COMBINE.out.comparison
    shared_coloc       = COLOC_DIVERGENCE_ANALYSIS.out.shared
    divergent_coloc    = COLOC_DIVERGENCE_ANALYSIS.out.divergent
    meta_only_coloc    = COLOC_DIVERGENCE_ANALYSIS.out.meta_only
    divergence_summary = COLOC_DIVERGENCE_ANALYSIS.out.summary
    ancestry_heatmap   = COLOC_ANCESTRY_HEATMAP.out.heatmap
    pooled_qtl         = POOL_QTL_DATASETS.out.pooled             // channel: [ type, pooled_qtl ]
    versions           = ch_versions
}
