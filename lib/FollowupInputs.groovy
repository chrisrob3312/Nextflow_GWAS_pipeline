/*
 * FollowupInputs: helpers for the post-GWAS follow-up subworkflows (FUNCTIONAL_ANNOT, VISUALIZATION).
 * Nextflow puts lib/ on the classpath; tests/test_followup_inputs.sh runs these with plain Groovy.
 */
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.zip.GZIPInputStream

class FollowupInputs {

    /*
     * The references each annotation tool needs and the file each one expects: one line per missing
     * parameter (empty when nothing is missing), so the launch check reports all of them at once.
     */
    static List<String> functionalAnnotMissing(List tools, Map p) {
        def missing = []
        def build = p.genome_build ?: 'GRCh38'
        if ('magma' in tools) {
            if (!p.magma_annotation) missing << "  --magma_annotation  : MAGMA gene location file (NCBI<build>.gene.loc, build matching genome_build = ${build}), from the MAGMA website"
            if (!p.magma_reference)  missing << "  --magma_reference   : PLINK LD reference for MAGMA: <prefix>.bed/.bim/.fam, or a directory of them named <ANCESTRY>.bed, ancestry-matched to each GWAS"
            // run_tractor sends the Tractor-GENESIS tables to MAGMA too: which of their P columns the gene test takes is
            // an OPEN OWNER DECISION (P_JOINT is the multi-df joint test, uncorrected for binary traits; P_TOTAL the
            // total-dose test), so it is asked for at launch instead of defaulting to P_JOINT
            if (p.run_tractor && !p.magma_p_col) missing << "  --magma_p_col       : OPEN OWNER DECISION: the P column MAGMA takes from the Tractor-GENESIS tables (run_tractor = true), e.g. 'P_TOTAL' or 'P_JOINT'; not chosen by the pipeline (or remove 'magma' from annotation_tools, or set run_tractor = false)"
        }
        if ('annovar' in tools) {
            if (!p.annovar_db)        missing << "  --annovar_db        : ANNOVAR humandb directory holding ${build == 'GRCh37' ? 'hg19' : 'hg38'}_<protocol>.txt for every annovar_protocols entry (annotate_variation.pl -downdb)"
            if (!p.annovar_protocols) missing << "  --annovar_protocols : comma-separated ANNOVAR databases, e.g. 'refGene', or 'refGene,<filter database as named in your humandb>'"
            if (!p.annovar_operations) {
                missing << "  --annovar_operations: one operation per annovar_protocols entry, comma-separated, same order (g gene-based, r region-based, f filter-based), e.g. 'g' for 'refGene'"
            } else if (p.annovar_protocols) {
                def np = p.annovar_protocols.toString().split(',').size()
                def no = p.annovar_operations.toString().split(',').size()
                if (np != no) missing << "  --annovar_operations: has ${no} entries but annovar_protocols has ${np}: give one operation per protocol"
            }
        }
        return missing
    }

    /* The leading "## key=value" lines and the column names of a (gzipped or plain) sumstats table. */
    static Map tableHeader(Object f) {
        Path path = (f instanceof Path) ? (Path) f : Paths.get(f.toString())
        InputStream raw = Files.newInputStream(path)
        InputStream is = path.toString().endsWith('.gz') || path.toString().endsWith('.bgz') ? new GZIPInputStream(raw) : raw
        def meta = []
        List cols = []
        is.withReader { r ->
            String line
            while ((line = r.readLine()) != null) {
                if (line.startsWith('##')) { meta << line; continue }
                cols = line.split('\t') as List
                break
            }
        }
        return [meta: meta, cols: cols]
    }

    /*
     * The P columns a Tractor-GENESIS table is plotted on, each as its own Manhattan / QQ: P_TOTAL (the
     * total-dose test) whenever it is there, and P_JOINT unless the table's "## P_JOINT=" line says it is
     * Fisher's combination (POOLED: descriptive) or was not tested (survival_relatedness = spagrm). The
     * per-ancestry P_<anc> columns are drawn as panels of the P_JOINT plot (--per-ancestry). A table with
     * neither column gives [null]: one plot on the plot scripts' own default column.
     */
    static List tractorPlotColumns(Object f) {
        def h = tableHeader(f)
        def tags = h.meta.collect { it.replaceFirst(/^##\s*/, '') }
        boolean pJointUsable = !tags.any { it.startsWith('P_JOINT=Fisher') || it.startsWith('P_JOINT=not tested') }
        def out = []
        if ('P_TOTAL' in h.cols) out << 'P_TOTAL'
        if ('P_JOINT' in h.cols && pJointUsable) out << 'P_JOINT'
        return out ?: [null]
    }

    /*
     * The P column GWAS_FILTER (bin/filter_gwas_results.py, no --p-col) selects its rows on for a Tractor table:
     * P_JOINT, or P_TOTAL when the "## P_JOINT=" line says Fisher's combination or not tested. A regional-plot
     * entry on any other column must not take its loci from that file (a locus significant only on P_TOTAL would
     * be missed): VISUALIZATION gives such an entry no GWAS_FILTER file, so its loci come from the full table.
     * null when the table has neither column (the filter's own default applies, as for the plots).
     */
    static String filterPColumn(Object f) {
        def h = tableHeader(f)
        def tags = h.meta.collect { it.replaceFirst(/^##\s*/, '') }
        boolean pJointUsable = !tags.any { it.startsWith('P_JOINT=Fisher') || it.startsWith('P_JOINT=not tested') }
        if ('P_JOINT' in h.cols && pJointUsable) return 'P_JOINT'
        if (!pJointUsable && 'P_TOTAL' in h.cols) return 'P_TOTAL'
        return null
    }

    /* The file-name tag of a plot entry: the analysis, then the P column when one is set. */
    static String plotTag(Map meta) {
        def parts = ["${meta.trait}", "${meta.ancestry ?: 'ALL'}"]
        if (meta.tractor_group) parts << "tractor_${meta.tractor_group}"
        if (meta.p_col) parts << "${meta.p_col}"
        return parts.join('.')
    }
}
