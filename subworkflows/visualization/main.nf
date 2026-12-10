/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VISUALIZATION SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Lambda GC, Manhattan and QQ per GWAS, regional plots at significant loci,
    Miami plots of each ancestry stratum against the reference stratum.
    Tractor-GENESIS tables are plotted too: one Manhattan / QQ / regional set per reported
    P column (P_TOTAL, the total-dose test, always when present; P_JOINT with its per-ancestry
    P_<anc> panels unless the table says it is Fisher's or untested:
    lib/FollowupInputs.groovy tractorPlotColumns). Their file names carry
    tractor_<group>.<P column> (conf/modules.config) so they never overwrite the standard
    GWAS plots of the same ancestry.
    Regional plots pair each GWAS_FILTER file with the sumstats it came from (by meta): a
    filtered file with no sumstats here (e.g. a survival SPA-Cox table, not plotted) is
    logged and left out, never handed on with an empty sumstats.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { LAMBDA_GC      } from '../../modules/local/lambda_gc'
include { MANHATTAN_PLOT } from '../../modules/local/manhattan_plot'
include { QQ_PLOT        } from '../../modules/local/qq_plot'
include { REGIONAL_PLOT  } from '../../modules/local/regional_plot'
include { MIAMI_PLOT     } from '../../modules/local/regional_plots_enhanced'

workflow VISUALIZATION {
    take:
    ch_gwas_results       // channel: [ meta, sumstats ]           (per-stratum GWAS)
    ch_tractor_results    // channel: [ meta, tractor_genesis.tsv.gz ] (Channel.empty() when Tractor is off)
    ch_significant        // channel: [ meta, GWAS_FILTER file ]     (any of the above, by the same meta)
    gene_annotation       // file or []

    main:
    ch_versions = Channel.empty()
    ch_plots = Channel.empty()

    // Every table to plot, under its own meta (a Tractor table's meta has tractor_group)
    ch_all_ss = ch_gwas_results.mix(ch_tractor_results)

    LAMBDA_GC(ch_all_ss)
    ch_versions = ch_versions.mix(LAMBDA_GC.out.versions)

    // GWAS_FILTER files grouped by meta: normally one per table. Two under one meta (the standard and the
    // SPA-Cox table of a trait share it) cannot be told apart, so that table's loci come from its sumstats.
    ch_sig_by_meta = ch_significant.groupTuple(by: 0)

    // [meta, sumstats, lambda, GWAS_FILTER file or []]; a filtered file without its sumstats is left out, logged
    ch_paired = ch_all_ss
        .join(LAMBDA_GC.out.lambda)
        .join(ch_sig_by_meta, remainder: true)
        .filter { row ->
            if (row[1] == null) {
                log.info "VISUALIZATION: ${row[0].id ?: ''} ${row[0].ancestry ?: ''} ${row[0].trait ?: ''}: a GWAS_FILTER file with no plotted sumstats (e.g. survival SPA-Cox): no regional plot"
                return false
            }
            return true
        }
        .map { row ->
            def meta = row[0]; def ss = row[1]; def lam = row[2]; def sigs = row.size() > 3 ? row[3] : null
            def sig = []
            if (sigs instanceof List && sigs.size() == 1) sig = sigs[0]
            else if (sigs instanceof List && sigs.size() > 1) log.warn "VISUALIZATION: ${FollowupInputs.plotTag(meta)}: ${sigs.size()} GWAS_FILTER files share this meta (standard and survival tables of one trait); the regional plots take their loci from the sumstats"
            else log.info "VISUALIZATION: ${FollowupInputs.plotTag(meta)}: no GWAS_FILTER file; the regional plots take their loci from the sumstats"
            [meta, ss, lam, sig]
        }

    // One plot entry per P column of a Tractor table; a standard GWAS keeps its meta and default column.
    // The GWAS_FILTER file selected its rows on ONE column (FollowupInputs.filterPColumn: P_JOINT, or P_TOTAL on a
    // Fisher / untested table): only the entry on that column takes its loci from it. Any other column's entry
    // (P_TOTAL beside P_JOINT) gets none, so create_regional_plots.R finds its loci in the full table on that
    // column; otherwise a locus significant on P_TOTAL but not suggestive on P_JOINT would never be plotted.
    ch_plot_entries = ch_paired.flatMap { meta, ss, lam, sig ->
        if (!meta.tractor_group) return [[meta, ss, lam, sig]]
        def fcol = FollowupInputs.filterPColumn(ss)
        FollowupInputs.tractorPlotColumns(ss).collect { pc ->
            def own_sig = (pc == null || pc == fcol) ? sig : []
            if (sig && pc != null && pc != fcol) log.info "VISUALIZATION: ${FollowupInputs.plotTag(meta + [p_col: pc])}: GWAS_FILTER selected on ${fcol ?: 'its default P column'}, not ${pc}: the regional plots take their ${pc} loci from the full table"
            [meta + [p_col: pc, plot_set: 'tractor'], ss, lam, own_sig]
        }
    }

    MANHATTAN_PLOT(ch_plot_entries.map { meta, ss, lam, sig -> [meta, ss, lam] })
    ch_plots = ch_plots.mix(MANHATTAN_PLOT.out.plots.map { m, f -> f })
    ch_versions = ch_versions.mix(MANHATTAN_PLOT.out.versions)

    QQ_PLOT(ch_plot_entries.map { meta, ss, lam, sig -> [meta, ss, lam] })
    ch_plots = ch_plots.mix(QQ_PLOT.out.plots.map { m, f -> f })
    ch_versions = ch_versions.mix(QQ_PLOT.out.versions)

    // Regional plots need the FULL sumstats (for the window) plus its own loci list
    REGIONAL_PLOT(ch_plot_entries.map { meta, ss, lam, sig -> [meta, ss, sig] }, gene_annotation ?: [])
    ch_plots = ch_plots.mix(REGIONAL_PLOT.out.plots.map { m, f -> f })
    ch_versions = ch_versions.mix(REGIONAL_PLOT.out.versions)

    // Miami: each stratum vs the reference stratum (EUR if present, else first); standard GWAS only
    ch_for_miami = ch_gwas_results
        .filter { meta, ss -> meta.ancestry }
        .map { meta, ss -> [[trait: meta.trait], meta.ancestry, ss] }
        .groupTuple(by: 0)
        .filter { t, ancs, files -> ancs.size() >= 2 }
        .flatMap { t, ancs, files ->
            def ref = ancs.indexOf('EUR') >= 0 ? ancs.indexOf('EUR') : 0
            def pairs = []
            for (int i = 0; i < ancs.size(); i++) {
                if (i != ref) pairs << [t + [anc1: ancs[ref], anc2: ancs[i], id: "${t.trait}.${ancs[ref]}_vs_${ancs[i]}"], files[ref], files[i]]
            }
            pairs
        }

    MIAMI_PLOT(ch_for_miami, 'ancestry', 'top', 'bottom')   // labels replaced by meta.anc1 / meta.anc2 in the process
    ch_plots = ch_plots.mix(MIAMI_PLOT.out.png.map { m, f -> f })
    ch_versions = ch_versions.mix(MIAMI_PLOT.out.versions)

    emit:
    plots     = ch_plots                 // channel: plot files
    lambda_gc = LAMBDA_GC.out.lambda     // channel: [ meta, lambda ]
    versions  = ch_versions
}
