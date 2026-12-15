/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FINE_MAPPING SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Within-ancestry : regions around GWAS signals -> PolyFun+SuSiE (when
                      annotations are given) or SuSiE-RSS with LD from a PLINK
                      reference (cohort-specific per ancestry, or a panel)
    Multi-ancestry  : MG-FLASH-FM (related traits), MultiSuSiE (one trait at a time, the default for
                      single_trait_fm: the Tractor-GENESIS strata, their null models and in-sample LD;
                      docs/methods/MULTISUSIE.md) or SuSiE-ME
    Credible sets from every method are merged per GWAS.
    FINEMAP and CAVIAR are not bundled: selecting them raises an error.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { EXTRACT_REGIONS } from '../../modules/local/fine_mapping_utils'
include { SUSIE_RSS       } from '../../modules/local/fine_mapping_utils'
include { CREDIBLE_SETS   } from '../../modules/local/fine_mapping_utils'
include { POLYFUN_SUSIE   } from '../../modules/local/polyfun_susie'
include { MG_FLASH_FM     } from '../../modules/local/mg_flash_fm'
include { SUSIE_ME        } from '../../modules/local/susie_me'
include { MULTISUSIE_PLAN  } from '../../modules/local/multisusie'
include { MULTISUSIE_FIT   } from '../../modules/local/multisusie'
include { MULTISUSIE_MERGE } from '../../modules/local/multisusie'

// The WINDOW_ID column of bin/multisusie_windows.py's windows.tsv ('##' lines first, then a header): one FIT task each
def multisusie_window_ids(windows_tsv) {
    def rows = windows_tsv.readLines().findAll { it && !it.startsWith('##') }
    if (!rows) error "MultiSuSiE: ${windows_tsv} has no header"
    def col = rows[0].split('\t').toList().indexOf('WINDOW_ID')
    if (col < 0) error "MultiSuSiE: ${windows_tsv} has no WINDOW_ID column"
    return rows.drop(1).collect { it.split('\t')[col] }
}

workflow FINE_MAPPING {
    take:
    ch_within_ancestry_input   // channel: [ meta, sumstats, method ]
    ch_multi_ancestry_input    // channel: [ [trait], [ancestries], [sumstats_files] ]
    multi_ancestry_method      // value: 'mg-flash-fm', 'multisusie' or 'susie-me'
    ch_multisusie_input        // channel: [ trait_meta, [strata], [tables], [null models], [vcfs], [tbis] ] ('multisusie';
                               //          Tractor-GENESIS: one entry per stratum, in the same order in every list)
    ld_reference_dir           // file: directory with <ancestry>.bed/bim/fam (or [])
    polyfun_annotations        // file: PolyFun annotation files (or [])
    window_kb                  // value
    max_causal                 // value

    main:
    ch_versions = Channel.empty()
    ch_within_results = Channel.empty()
    ch_multi_results = Channel.empty()
    ch_cs = Channel.empty()

    // ------------------------------------------------------------------
    // Within-ancestry
    // ------------------------------------------------------------------
    ch_within_ancestry_input
        .map { meta, ss, method -> [meta + [fm_method: method], ss] }
        .set { ch_within }

    EXTRACT_REGIONS(ch_within, window_kb, params.fm_region_p ?: 5e-8)
    ch_versions = ch_versions.mix(EXTRACT_REGIONS.out.versions)

    EXTRACT_REGIONS.out.region_sumstats
        .branch {
            polyfun: it[0].fm_method == 'polyfun-susie' && polyfun_annotations
            susie:   it[0].fm_method in ['susie', 'polyfun-susie']   // polyfun without annotations -> SuSiE
            other:   true
        }
        .set { ch_fm }

    ch_fm.other.subscribe { meta, files ->
        error "within_ancestry_fm = '${meta.fm_method}' is not bundled. Use 'polyfun-susie' (needs --polyfun_annotations) or 'susie'."
    }

    if (polyfun_annotations) {
        POLYFUN_SUSIE(ch_fm.polyfun, ld_reference_dir, max_causal)
        ch_within_results = ch_within_results.mix(POLYFUN_SUSIE.out.results)
        ch_cs = ch_cs.mix(POLYFUN_SUSIE.out.credible_sets)
        ch_versions = ch_versions.mix(POLYFUN_SUSIE.out.versions)
    }

    SUSIE_RSS(ch_fm.susie, ld_reference_dir, max_causal)
    ch_within_results = ch_within_results.mix(SUSIE_RSS.out.results)
    ch_cs = ch_cs.mix(SUSIE_RSS.out.credible_sets)
    ch_versions = ch_versions.mix(SUSIE_RSS.out.versions)

    // ------------------------------------------------------------------
    // Multi-ancestry
    // ------------------------------------------------------------------
    ch_multi = ch_multi_ancestry_input.filter { trait_meta, ancestries, ss -> ancestries.size() >= 2 }

    if (multi_ancestry_method == 'mg-flash-fm') {
        MG_FLASH_FM(ch_multi, ld_reference_dir, window_kb, max_causal)
        ch_multi_results = MG_FLASH_FM.out.results
        ch_cs = ch_cs.mix(MG_FLASH_FM.out.credible_sets)
        ch_versions = ch_versions.mix(MG_FLASH_FM.out.versions)
    } else if (multi_ancestry_method == 'multisusie') {
        // One trait at a time across its strata (Rossen et al. 2026): the plan (samples, N, events, varY; hits and
        // windows), one FIT task per window, then the merge (one PIP per variant) and its QC gate
        ch_msus = ch_multisusie_input.filter { trait_meta, strata, ss, nm, vcf, tbi ->
            if (strata.size() < 2) log.warn "MultiSuSiE ${trait_meta.trait}: excluded: K=${strata.size()} < 2 (${strata.join(',') ?: 'no stratum'}): multi-ancestry fine-mapping needs two strata or more"
            strata.size() >= 2
        }
        MULTISUSIE_PLAN(ch_msus.map { trait_meta, strata, ss, nm, vcf, tbi -> [trait_meta, strata, ss, nm] })
        ch_versions = ch_versions.mix(MULTISUSIE_PLAN.out.versions)

        ch_msus_fit = MULTISUSIE_PLAN.out.plan
            .flatMap { trait_meta, windows, inputs, slices ->
                multisusie_window_ids(windows).collect { wid -> [trait_meta.trait, trait_meta, wid, windows, inputs, slices] } }
            .combine(ch_msus.map { trait_meta, strata, ss, nm, vcf, tbi -> [trait_meta.trait, strata, vcf, tbi] }, by: 0)
            .map { trait, trait_meta, wid, windows, inputs, slices, strata, vcf, tbi -> [trait_meta, wid, windows, inputs, slices, strata, vcf, tbi] }
        MULTISUSIE_FIT(ch_msus_fit)
        ch_versions = ch_versions.mix(MULTISUSIE_FIT.out.versions)

        // every window of a trait (none when the trait has no hit: the merge then writes empty tables, said)
        ch_msus_fitted = MULTISUSIE_FIT.out.window
            .map { trait_meta, wid, dir, qc -> [trait_meta.trait, dir, qc] }
            .groupTuple(by: 0)
            .map { trait, dirs, qcs -> [trait, [dirs, qcs]] }
        ch_msus_merge = MULTISUSIE_PLAN.out.plan
            .map { trait_meta, windows, inputs, slices -> [trait_meta.trait, trait_meta, windows] }
            .join(MULTISUSIE_PLAN.out.qc.map { trait_meta, qc -> [trait_meta.trait, qc] })
            .join(ch_msus_fitted, remainder: true)
            .filter { it[1] != null }
            .map { trait, trait_meta, windows, plan_qc, fit -> [trait_meta, windows, plan_qc, fit ? fit[0] : [], fit ? fit[1] : []] }
        MULTISUSIE_MERGE(ch_msus_merge)
        ch_multi_results = MULTISUSIE_MERGE.out.results
        ch_cs = ch_cs.mix(MULTISUSIE_MERGE.out.credible_sets)
        ch_versions = ch_versions.mix(MULTISUSIE_MERGE.out.versions)
    } else if (multi_ancestry_method == 'susie-me') {
        SUSIE_ME(ch_multi, ld_reference_dir, max_causal)
        ch_multi_results = SUSIE_ME.out.results
        ch_cs = ch_cs.mix(SUSIE_ME.out.credible_sets)
        ch_versions = ch_versions.mix(SUSIE_ME.out.versions)
    } else {
        error "multi_ancestry_fm / single_trait_fm = '${multi_ancestry_method}' is not bundled. Use 'mg-flash-fm', 'multisusie' or 'susie-me'."
    }

    // ------------------------------------------------------------------
    // Credible sets merged per trait
    // ------------------------------------------------------------------
    ch_cs_by_trait = ch_cs
        .map { meta, f -> [[trait: meta.trait], f] }
        .groupTuple(by: 0)

    CREDIBLE_SETS(ch_cs_by_trait)
    ch_versions = ch_versions.mix(CREDIBLE_SETS.out.versions)

    emit:
    fine_mapping_results = ch_within_results.mix(ch_multi_results)   // channel: [ meta, results ]
    credible_sets        = CREDIBLE_SETS.out.credible_sets            // channel: [ meta(trait), credible_sets.tsv ]
    regions              = EXTRACT_REGIONS.out.regions                // channel: [ meta, regions.tsv ]
    within_ancestry      = ch_within_results
    multi_ancestry       = ch_multi_results
    versions             = ch_versions
}
