// SCALABLE workflow
// hifiasm-based ONT long-read assembly (scalable mode, ONT's "scalable (near) T2T" method) —
// see CLAUDE.md §11. Reads params.* the same way workflows/expert.nf's EXPERT workflow does;
// main.nf has already validated (--long_reads required, exactly-one-of mat/pat, exactly-one-of
// hic1/hic2, trio+Hi-C mutually exclusive) before this is called.
//
// Sub-mode is inferred (trio > Hi-C > default). PREPARE_LONGREADS is reused for every read
// source that might need merging or BAM/FASTQ normalization (--long_reads always; --pat_reads/
// --mat_reads in trio mode; --hic_reads_1/2 in Hi-C mode when more than one file per mate) — DSL2 forbids invoking the same process more than once in one
// workflow scope, so each is imported under its own alias, same pattern as BAM_TO_FASTQ_ULK/
// _POREC/etc. in workflows/expert.nf. YAK_COUNT is likewise aliased per parent (both always
// called together when trio mode fires).

include { PREPARE_LONGREADS as PREPARE_LONGREADS_LONGREADS } from '../modules/local/common.nf'
include { PREPARE_LONGREADS as PREPARE_LONGREADS_PAT       } from '../modules/local/common.nf'
include { PREPARE_LONGREADS as PREPARE_LONGREADS_MAT       } from '../modules/local/common.nf'
include { PREPARE_LONGREADS as PREPARE_LONGREADS_HIC_R1    } from '../modules/local/common.nf'
include { PREPARE_LONGREADS as PREPARE_LONGREADS_HIC_R2    } from '../modules/local/common.nf'
include { SEQKIT_STATS as SEQKIT_STATS_LONGREADS } from '../modules/local/raw_qc.nf'
include { NANOPLOT                               } from '../modules/local/raw_qc.nf'
include { YAK_COUNT as YAK_COUNT_PAT } from '../modules/local/yak_count.nf'
include { YAK_COUNT as YAK_COUNT_MAT } from '../modules/local/yak_count.nf'
include { HIFIASM ; GFA_TO_FASTA }    from '../modules/local/hifiasm.nf'

// Splits a comma-separated --long_reads/--pat_reads/--mat_reads/--hic_reads_1/--hic_reads_2
// value into files + a shared extension ('bam' | 'fastq' | 'fastq.gz') — same pattern as
// workflows/expert.nf's splitReadsParam().
def splitReadsParam(String paramName, String pathsStr) {
    def files = pathsStr.split(',').collect { file(it.trim()) }
    def exts  = files.collect { f ->
        def n = f.name.toLowerCase()
        n.endsWith('.bam')                                ? 'bam' :
        (n.endsWith('.fastq.gz') || n.endsWith('.fq.gz'))  ? 'fastq.gz' :
                                                              'fastq'
    }.unique()
    if (exts.size() > 1) {
        error "--${paramName}: comma-separated inputs mix file types (${exts.join(', ')}) — " +
              "all entries must be the same type (all .bam, or all .fastq/.fastq.gz)."
    }
    [ files, exts[0] ]
}

workflow SCALABLE {

    // --- Sub-mode selection: trio > Hi-C > default ---------------------------
    def has_trio = (params.mat_reads as boolean) && (params.pat_reads as boolean)
    def has_hic  = (params.hic_reads_1 as boolean) && (params.hic_reads_2 as boolean)

    // --- Step 1: normalize long reads (merge multi-flowcell + BAM/FASTQ -> FASTQ) -----------
    def (long_files, long_ext) = splitReadsParam('long_reads', params.long_reads)
    longreads_out   = PREPARE_LONGREADS_LONGREADS(Channel.of([ 'longreads', long_files, long_ext ]))
    longreads_fastq = longreads_out.fastq.map { label, fastq -> fastq }

    // --- Step 2: pre-assembly QC, same as expert mode -------------------------
    SEQKIT_STATS_LONGREADS(longreads_out.fastq)

    if (params.plot.toString().toLowerCase() == 'true') {
        NANOPLOT(longreads_fastq)
    }

    // --- Step 3: trio phasing (yak), only when both parents are given --------
    if (has_trio) {
        // Each parent may be a comma-separated list — PREPARE_LONGREADS merges it into one FASTQ.
        def (pat_files, pat_ext) = splitReadsParam('pat_reads', params.pat_reads)
        def (mat_files, mat_ext) = splitReadsParam('mat_reads', params.mat_reads)
        pat_fastq = PREPARE_LONGREADS_PAT(Channel.of([ 'pat', pat_files, pat_ext ])).fastq.map { label, fastq -> fastq }
        mat_fastq = PREPARE_LONGREADS_MAT(Channel.of([ 'mat', mat_files, mat_ext ])).fastq.map { label, fastq -> fastq }

        pat_yak_ch = YAK_COUNT_PAT(pat_fastq.map { fq -> [ 'pat', fq ] }).yak.map { label, yak -> yak }
        mat_yak_ch = YAK_COUNT_MAT(mat_fastq.map { fq -> [ 'mat', fq ] }).yak.map { label, yak -> yak }
        yak_ch     = pat_yak_ch.combine(mat_yak_ch)
    }
    else {
        yak_ch = Channel.of([ [], [] ])
    }

    // --- Step 4: Hi-C pair, only when both are given --------------------------
    // A single FASTQ/FASTQ.GZ per mate goes straight to hifiasm (it reads .gz itself — no point
    // decompressing ~30x of Hi-C). Multiple files per mate (or BAM) are merged to one plain FASTQ
    // per mate first; R1 and R2 lists are merged in the same order, so read pairing is preserved.
    // main.nf has already checked both lists have the same length.
    if (has_hic) {
        def (hic1_files, hic1_ext) = splitReadsParam('hic_reads_1', params.hic_reads_1)
        def (hic2_files, hic2_ext) = splitReadsParam('hic_reads_2', params.hic_reads_2)
        if (hic1_files.size() == 1 && hic1_ext != 'bam' && hic2_ext != 'bam') {
            hic_ch = Channel.of([ hic1_files[0], hic2_files[0] ])
        }
        else {
            hic1_ch = PREPARE_LONGREADS_HIC_R1(Channel.of([ 'hic_r1', hic1_files, hic1_ext ])).fastq.map { label, f -> f }
            hic2_ch = PREPARE_LONGREADS_HIC_R2(Channel.of([ 'hic_r2', hic2_files, hic2_ext ])).fastq.map { label, f -> f }
            hic_ch  = hic1_ch.combine(hic2_ch)
        }
    }
    else {
        hic_ch = Channel.of([ [], [] ])
    }

    // --- Step 5: hifiasm assembly -> GFA -> FASTA ------------------------------
    HIFIASM(longreads_fastq, hic_ch, yak_ch)
    GFA_TO_FASTA(HIFIASM.out.gfas.flatten())
}
