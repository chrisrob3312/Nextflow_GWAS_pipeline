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

    /* The file-name tag of a plot entry: the analysis, then the P column when one is set. */
    static String plotTag(Map meta) {
        def parts = ["${meta.trait}", "${meta.ancestry ?: 'ALL'}"]
        if (meta.tractor_group) parts << "tractor_${meta.tractor_group}"
        if (meta.p_col) parts << "${meta.p_col}"
        return parts.join('.')
    }
}
