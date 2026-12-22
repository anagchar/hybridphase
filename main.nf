#!/usr/bin/env nextflow
/*
 * hybridphase
 *
 *   BAM ── Clair3 ── germline het SNPs ─┬─ read phasing (WhatsHap | LongPhase)  ── read blocks (PS)
 *                                       └─ population phasing (SHAPEIT4 | Beagle) ─┐
 *                                            read blocks + population phase ── hybrid merge ── chromosome-scale phase
 *                                                                   ── haplotag BAM ── QC + HTML report
 *
 * Every combination of --read_phaser x --pop_phaser is run (usually one of each).
 *
 * Modes (variant calling -> read phasing; population phasing onwards is the same):
 *   normal        (default)               Clair3 on --bam -> WhatsHap and/or LongPhase
 *   tumor-only    --sample_type tumor     ClairS-TO on --bam (germline = FILTER NonSomatic / INFO Verdict_Germline)
 *                                         -> LongPhase-TO (LOH-aware, purity / ploidy)
 *   tumor+normal  --normal_bam            ClairS (germline from Clair3 on the normal) -> LongPhase-S phase on the
 *                                         normal reads; the tumor (--bam) is haplotagged, plus LongPhase-S somatic haplotags
 */

include { DROP_DUPLICATES; CLAIR3; FILTER_HET_SNPS;
          CLAIRS_TO; FILTER_TUMOR_GERMLINE; CLAIRS }     from './modules/local/variant_calling'
include { WHATSHAP_PHASE; LONGPHASE_PHASE; LONGPHASE_S_PHASE } from './modules/local/read_phasing'
include { SHAPEIT4; BEAGLE }                             from './modules/local/pop_phasing'
include { HYBRID_MERGE; JUNCTION_SPLIT; JUNCTION_SCORE;
          CONCAT_PHASED; COMPARE_READS_FINAL }                           from './modules/local/hybrid'
include { HAPLOTAG; HAPLOTAG_COUNTS }                    from './modules/local/haplotag'
include { CELLSNP; ASCAT_TABLES }                        from './modules/local/single_cell'
include { DIPCALL; TRUTH_CONFIDENT; COMPARE_TRUTH }       from './modules/local/truth'
include { ASM_INDEX; ASM_MAP; HIPHAP; ASM_TAG }         from './modules/local/assembly_haplotag'
include { LONGPHASE_TO; LONGPHASE_TO_BLOCKS; LONGPHASE_S } from './modules/local/tumor_phasing'
include { REPORT }                                       from './modules/local/report'

// '1-22' / '21,22' / 'chr1-chr5,X' -> [chr1, ...]
def parseChroms(spec, prefix) {
    spec.toString().tokenize(',').collectMany { tok ->
        def t = tok.trim()
        if (prefix) t = t.replace(prefix.toString(), '')
        if (t ==~ '[0-9]+-[0-9]+') {
            def ab = t.tokenize('-').collect { x -> x as int }
            return (ab[0]..ab[1]).collect { n -> "${prefix}${n}".toString() }
        }
        return ["${prefix}${t}".toString()]
    }
}

def splitList(v) { v.toString().tokenize(',')*.trim().findAll { it } }

def findIndex(String path, List candidates) {
    def hit = candidates.collect { c -> file(c) }.find { f -> f.exists() }
    if (!hit) error "No index found for ${path} (tried: ${candidates.join(', ')})"
    return hit
}

// per-chromosome VCFs of one id -> [id, publish dir, vcfs, tbis] in chromosome order
def byChrom(id, pubdir, cs, vs, ts, chromIndex) {
    def o = (0..<cs.size()).toList().sort { i -> chromIndex[cs[i]] }
    return [id, pubdir, o.collect { i -> vs[i] }, o.collect { i -> ts[i] }]
}

def stripSuffix(String s, String suf) { s.endsWith(suf) ? s.substring(0, s.length() - suf.length()) : s }

workflow {
    // ---------------------------------------------------------------- parameters
    if (!params.bam) error "Please provide --bam"
    if (!params.ref) error "Please provide --ref"
    if (!(params.sample_type in ['normal', 'tumor'])) error "--sample_type must be normal or tumor"
    def mode = params.normal_bam ? 'tumor_normal' : params.sample_type == 'tumor' ? 'tumor_only' : 'normal'
    if (mode != 'tumor_only' && !params.vcf && !params.clair3_model_dir)
        error "Please provide --clair3_model_dir (or an existing Clair3 VCF with --vcf)"
    def normal_id = (params.normal_sample ?: "${params.sample}_normal").toString()
    if (params.normal_bam && normal_id == params.sample.toString()) error "--normal_sample must differ from --sample"
    def do_lps = mode == 'tumor_normal' && params.somatic_haplotag && params.somatic_calling
    def labels = splitList(params.tumor_germline_labels)
    if (mode == 'tumor_only' && (!labels || labels - ['nonsomatic', 'verdict']))
        error "--tumor_germline_labels: nonsomatic and/or verdict"
    def caller = params.vcf ? "existing calls: ${params.vcf}" :
                 mode == 'tumor_only' ? "ClairS-TO (${params.clairsto_platform})" :
                 mode == 'tumor_normal' ? "Clair3 on the normal (${params.clair3_model})" + (params.somatic_calling ? " + ClairS (${params.clairs_platform})" : '') :
                 "Clair3 (${params.clair3_model})"

    // read phasers per mode: normal -> whatshap and/or longphase; tumor-only -> longphase_to; tumor + normal -> longphase_s
    def mode_phasers = [normal: ['whatshap', 'longphase'], tumor_only: ['longphase_to'], tumor_normal: ['longphase_s']]
    def read_phasers = params.read_phaser ? splitList(params.read_phaser) : [mode_phasers[mode][0]]
    def pop_phasers  = splitList(params.pop_phaser)
    def bad_r = read_phasers - mode_phasers[mode]
    def bad_p = pop_phasers - ['shapeit4', 'beagle', 'none']
    if (bad_r) error "--read_phaser ${bad_r} does not fit ${mode} mode. Use ${mode_phasers[mode].join(' and/or ')} " +
                     "(normal: whatshap/longphase; --sample_type tumor: longphase_to; --normal_bam: longphase_s)"
    if (bad_p) error "Unknown --pop_phaser: ${bad_p}. Use shapeit4, beagle and/or none"
    if ('longphase_to' in read_phasers && !params.longphase_to_caller && !params.clairsto_platform.toString().endsWith('_ss') && !params.clairsto_platform.toString().endsWith('_ssrs'))
        error "LongPhase-TO needs ClairS-TO calls from an _ss or _ssrs model (--clairsto_platform ${params.clairsto_platform}); " +
              "or set --longphase_to_caller clairs_to_ss|clairs_to_ssrs"
    if (!(params.hybrid_merge in ['orient', 'whatshap'])) error "--hybrid_merge must be orient or whatshap"
    if ((params.hap1 && !params.hap2) || (params.hap2 && !params.hap1)) error "--hap1 and --hap2 go together (haplotype-resolved assembly)"
    if (params.truth_vcf && params.hap1) error "Give either --hap1/--hap2 or --truth_vcf, not both"
    if (!(params.haplotag_tool in ['whatshap', 'longphase'])) error "--haplotag_tool must be whatshap or longphase"

    def chroms     = parseChroms(params.chroms, params.chr_prefix)
    def chromIndex = chroms.withIndex().collectEntries { c, i -> [(c): i] }
    def combos     = [read_phasers, pop_phasers].combinations().collect { "${it[0]}_${it[1]}".toString() }
    def ht_combo   = params.haplotag_combo ?: combos[0]
    if (!(ht_combo in combos)) error "--haplotag_combo ${ht_combo} is not one of the combinations run: ${combos}"

    log.info """
    ==============================================================
     hybridphase ${workflow.manifest.version}
    ==============================================================
     sample        : ${params.sample}
     mode          : ${mode.replace('_', '-')}
     bam           : ${params.bam}${params.normal_bam ? "\n     normal bam    : ${params.normal_bam} (${normal_id})" : ''}
     reference     : ${params.ref}
     variant calls : ${caller}
     chromosomes   : ${chroms.first()} .. ${chroms.last()} (${chroms.size()})
     combinations  : ${combos.join(', ')}  (merge: ${params.hybrid_merge})
     drop dups     : ${params.drop_duplicates}
     truth         : ${params.hap1 && params.assembly_truth ? 'dipcall on --hap1/--hap2' : params.truth_vcf ?: 'none'}
     assembly tags : ${params.hap1 && params.assembly_haplotag ? 'HipHap on --hap1 / --hap2 (under development)' : 'no'}
     haplotag      : ${params.haplotag ? "${ht_combo} with ${params.haplotag_tool}" : 'no'}
     outdir        : ${params.outdir}/${params.sample}
    ==============================================================
    """.stripIndent()

    def bam = file(params.bam, checkIfExists: true)
    def bai = findIndex(params.bam, ["${params.bam}.bai", "${stripSuffix(params.bam.toString(), '.bam')}.bai", "${params.bam}.csi"])
    def ref = file(params.ref, checkIfExists: true)
    def fai = file("${params.ref}.fai", checkIfExists: true)
    ch_bam_in = Channel.value([bam, bai])           // original BAM (the tumor in tumor modes): VCF-haplotagged, single cells
    ch_ref    = Channel.value([ref, fai])
    ch_bams_in = Channel.of([params.sample, bam, bai])
    if (params.normal_bam) {
        def nbai = findIndex(params.normal_bam, ["${params.normal_bam}.bai", "${stripSuffix(params.normal_bam.toString(), '.bam')}.bai", "${params.normal_bam}.csi"])
        ch_bams_in = ch_bams_in.mix(Channel.of([normal_id, file(params.normal_bam, checkIfExists: true), nbai]))
    }

    // ---------------------------------------------------------------- 0. duplicate-flagged reads out
    if (params.drop_duplicates) {
        DROP_DUPLICATES(ch_bams_in)
        ch_bams    = DROP_DUPLICATES.out.bam
        ch_dup_tsv = DROP_DUPLICATES.out.stats
    } else {
        ch_bams    = ch_bams_in
        ch_dup_tsv = Channel.empty()
    }
    // [id, bam, bai] of the sample (tumor in tumor modes) and of the normal
    ch_bam_id    = ch_bams.filter { it[0] == params.sample }.first()
    ch_bam       = ch_bam_id.map { id, b, i -> [b, i] }                 // assembly haplotagging; calling / phasing unless paired
    ch_normal_id = params.normal_bam ? ch_bams.filter { it[0] == normal_id }.first() : Channel.empty()
    // the BAM whose reads build the read blocks: the normal in tumor+normal mode
    ch_phase_bam = params.normal_bam ? ch_normal_id.map { id, b, i -> [b, i] } : ch_bam

    // ---------------------------------------------------------------- 1. variant calling
    // --vcf: existing calls of the sample that gives the germline SNPs (the normal in tumor+normal mode)
    def ext_vcf = Channel.empty()
    if (params.vcf) {
        def tbi = findIndex(params.vcf, ["${params.vcf}.tbi", "${params.vcf}.csi"])
        ext_vcf = Channel.value([mode == 'tumor_normal' ? normal_id : params.sample.toString(), file(params.vcf, checkIfExists: true), tbi])
    }
    if (mode == 'tumor_only') {
        if (params.vcf) {
            ch_vcf = ext_vcf
        } else {
            CLAIRS_TO(ch_bam_id, ch_ref)
            ch_vcf = CLAIRS_TO.out.vcf
        }
        FILTER_TUMOR_GERMLINE(ch_vcf)
        ch_het_out = FILTER_TUMOR_GERMLINE.out
    } else {
        if (params.vcf) {
            ch_vcf = ext_vcf
        } else {
            CLAIR3(mode == 'tumor_normal' ? ch_normal_id : ch_bam_id, ch_ref, file(params.clair3_model_dir, checkIfExists: true))
            ch_vcf = CLAIR3.out.vcf
        }
        FILTER_HET_SNPS(ch_vcf)
        ch_het_out = FILTER_HET_SNPS.out
        if (mode == 'tumor_normal' && params.somatic_calling) {
            CLAIRS(ch_bam_id, ch_normal_id, ch_vcf.first(), ch_ref)
        }
    }

    ch_het       = ch_het_out.vcf.map { s, v, t -> [v, t] }.first()
    ch_chrom_het = Channel.fromList(chroms).combine(ch_het)                    // [chrom, vcf, tbi]

    // ---------------------------------------------------------------- 2. read-based phasing
    ch_reads = Channel.empty()                                                 // [read_phaser, chrom, vcf, tbi]
    if ('whatshap' in read_phasers) {
        WHATSHAP_PHASE(ch_chrom_het, ch_phase_bam, ch_ref)
        ch_reads = ch_reads.mix(WHATSHAP_PHASE.out.vcf)
    }
    if ('longphase' in read_phasers) {
        LONGPHASE_PHASE(ch_chrom_het, ch_phase_bam, ch_ref)
        ch_reads = ch_reads.mix(LONGPHASE_PHASE.out.vcf)
    }
    if ('longphase_s' in read_phasers) {                                       // tumor + normal: the normal reads
        LONGPHASE_S_PHASE(ch_chrom_het, ch_phase_bam, ch_ref)
        ch_reads = ch_reads.mix(LONGPHASE_S_PHASE.out.vcf)
    }
    ch_lpto_files = Channel.empty()
    if ('longphase_to' in read_phasers) {
        // genome-wide on the raw ClairS-TO calls, then cut into per-chromosome blocks on the shared het SNP set
        ch_indel = params.vcf ? Channel.value([]) : CLAIRS_TO.out.indel.collect().ifEmpty([])
        LONGPHASE_TO(ch_vcf, ch_indel, ch_phase_bam, ch_ref)
        LONGPHASE_TO_BLOCKS(LONGPHASE_TO.out.vcf, ch_het, LONGPHASE_TO.out.loh.collect().ifEmpty([]),
                            LONGPHASE_TO.out.purple.collect().ifEmpty([]), chroms)
        ch_reads = ch_reads.mix(LONGPHASE_TO_BLOCKS.out.vcfs.flatMap { vs, ts ->
            def vl = (vs instanceof List ? vs : [vs]).sort { f -> f.name }
            def tl = (ts instanceof List ? ts : [ts]).sort { f -> f.name }
            [vl, tl].transpose().collect { v, t -> ['longphase_to', stripSuffix(v.name.toString(), '.vcf.gz').replace('reads_longphase_to_', ''), v, t] }
        })
        ch_lpto_files = LONGPHASE_TO_BLOCKS.out.summary.mix(LONGPHASE_TO_BLOCKS.out.loh)
    }

    // truth-free junction test: split every large read block in two, hide the link
    def do_junction = params.junction_test && pop_phasers.any { it != 'none' }
    if (do_junction) {
        JUNCTION_SPLIT(ch_reads)
        ch_split = JUNCTION_SPLIT.out.vcf
    } else {
        ch_split = Channel.empty()
    }

    // ---------------------------------------------------------------- 3. population-based phasing
    ch_pop       = Channel.empty()                                             // [read_phaser, pop_phaser, chrom, vcf, tbi]
    ch_pop_split = Channel.empty()
    if ('shapeit4' in pop_phasers) {
        SHAPEIT4(ch_reads.map { rp, c, v, t -> [rp, c, v, t, 'full'] }
                         .mix(ch_split.map { rp, c, v, t -> [rp, c, v, t, 'split'] }))
        ch_pop       = ch_pop.mix(SHAPEIT4.out.vcf.filter { it[3] == 'full' }.map { rp, pp, c, m, v, t -> [rp, pp, c, v, t] })
        ch_pop_split = ch_pop_split.mix(SHAPEIT4.out.vcf.filter { it[3] == 'split' }.map { rp, pp, c, m, v, t -> [rp, pp, c, v, t] })
    }
    if ('beagle' in pop_phasers) {
        BEAGLE(ch_chrom_het)
        // Beagle never sees the reads: one run per chromosome serves every read phaser and the junction test
        ch_beagle    = ch_reads.map { rp, c, v, t -> [c, rp] }.combine(BEAGLE.out.vcf, by: 0)
                               .map { c, rp, v, t -> [rp, 'beagle', c, v, t] }
        ch_pop       = ch_pop.mix(ch_beagle)
        ch_pop_split = ch_pop_split.mix(ch_beagle)
    }
    if ('none' in pop_phasers) {
        ch_pop = ch_pop.mix(ch_reads.map { rp, c, v, t -> [rp, 'none', c, v, t] })
    }

    // ---------------------------------------------------------------- 4. hybrid merge per chromosome
    ch_merge_in = ch_reads.map { rp, c, v, t -> [[rp, c], v, t] }
        .combine(ch_pop.map { rp, pp, c, v, t -> [[rp, c], pp, v, t] }, by: 0)
        .map { k, rv, rt, pp, pv, pt -> ["${k[0]}_${pp}".toString(), pp, k[1], rv, rt, pv, pt] }
    HYBRID_MERGE(ch_merge_in, ch_het, ch_phase_bam, ch_ref)

    // ---------------------------------------------------------------- 5. genome-wide VCFs (read-only and hybrid)
    ch_concat_in = HYBRID_MERGE.out.vcf
        .groupTuple(by: 0, size: chroms.size())
        .map { combo, cs, vs, ts -> byChrom(combo, "03_hybrid_phasing/${combo}", cs, vs, ts, chromIndex) }
        .mix(ch_reads.map { rp, c, v, t -> ["${rp}_reads".toString(), c, v, t] }
                     .groupTuple(by: 0, size: chroms.size())
                     .map { id, cs, vs, ts -> byChrom(id, "02_read_phasing/${stripSuffix(id, '_reads')}", cs, vs, ts, chromIndex) })
    CONCAT_PHASED(ch_concat_in)

    ch_final = CONCAT_PHASED.out.vcf.filter { it[0] in combos }                // [combo, vcf, tbi]
    ch_reads_genome = CONCAT_PHASED.out.vcf.filter { it[0].endsWith('_reads') }
        .map { id, v, t -> [stripSuffix(id, '_reads'), v, t] }

    // ---------------------------------------------------------------- 6. truth-free QC
    COMPARE_READS_FINAL(
        ch_final.filter { !it[0].endsWith('_none') }
                .map { id, v, t -> [id.substring(0, id.lastIndexOf('_')), id, v, t] }       // <read>_<pop>; read may hold '_'
                .combine(ch_reads_genome, by: 0)
                .map { rp, id, v, t, rv, rt -> [id, v, t, rv, rt] })

    if (do_junction) {
        ch_junction_in = ch_reads.map { rp, c, v, t -> [[rp, c], v, t] }
            .join(JUNCTION_SPLIT.out.vcf.map { rp, c, v, t -> [[rp, c], v, t] })
            .join(JUNCTION_SPLIT.out.splits.map { rp, c, s -> [[rp, c], s] })
            .combine(ch_pop_split.map { rp, pp, c, v, t -> [[rp, c], pp, v, t] }, by: 0)
            .map { k, rv, rt, sv, st, s, pp, pv, pt -> ["${k[0]}_${pp}".toString(), k[1], rv, rt, sv, st, s, pv, pt] }
        JUNCTION_SCORE(ch_junction_in)
        ch_junctions = JUNCTION_SCORE.out.tsv
            .collectFile(keepHeader: true, storeDir: "${params.outdir}/${params.sample}/04_qc/junction_test") { combo, f -> ["junctions_${combo}.tsv", f] }
    } else {
        ch_junctions = Channel.empty()
    }

    ch_orientation = HYBRID_MERGE.out.orientation
        .collectFile(keepHeader: true, storeDir: "${params.outdir}/${params.sample}/04_qc/block_orientation") { combo, c, f -> ["orientation_${combo}.tsv", f] }

    // ---------------------------------------------------------------- 6b. optional truth benchmark
    if ((params.hap1 && params.assembly_truth) || params.truth_vcf) {
        if (params.hap1) {
            DIPCALL(Channel.value([file(params.hap1, checkIfExists: true), file(params.hap2, checkIfExists: true)]), ch_ref)
            ch_truth_raw = DIPCALL.out.truth
        } else {
            ch_truth_raw = Channel.value([file(params.truth_vcf, checkIfExists: true),
                                          params.truth_bed ? file(params.truth_bed, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")])
        }
        TRUTH_CONFIDENT(ch_truth_raw)
        // every phased VCF of the run: read-only blocks and all hybrid combinations
        COMPARE_TRUTH(CONCAT_PHASED.out.vcf.combine(TRUTH_CONFIDENT.out.vcf))
        ch_truth_files = COMPARE_TRUTH.out.tsv.flatMap { id, t, b -> [t, b] }
    } else {
        ch_truth_files = Channel.empty()
    }

    // ---------------------------------------------------------------- 7. haplotag
    ch_ht_vcf = ch_final.filter { it[0] == ht_combo }
    if (params.haplotag) {
        HAPLOTAG(ch_ht_vcf, ch_bam_in, ch_ref)
        HAPLOTAG_COUNTS(HAPLOTAG.out.bam)
        ch_ht_counts = HAPLOTAG_COUNTS.out.tsv
    } else {
        ch_ht_counts = Channel.empty()
    }

    // ---------------------------------------------------------------- 7a. tumor+normal: somatic haplotags (LongPhase-S)
    if (do_lps) {
        ch_somatic = CLAIRS.out.vcf.map { s, v, t -> [v, t] }.mix(CLAIRS.out.indel).flatten().collect()
        LONGPHASE_S(ch_ht_vcf, ch_normal_id, ch_bam_in, ch_somatic, ch_ref)
        ch_lps_files = LONGPHASE_S.out.counts.mix(LONGPHASE_S.out.purity)
    } else {
        ch_lps_files = Channel.empty()
    }

    // ---------------------------------------------------------------- 7b. optional assembly-based haplotagging
    if (params.hap1 && params.assembly_haplotag) {
        ASM_INDEX(Channel.value([file(params.hap1, checkIfExists: true), file(params.hap2, checkIfExists: true)]))
        ASM_MAP(ch_bam, ASM_INDEX.out.mmi)                 // duplicate-filtered reads
        HIPHAP(ASM_MAP.out.bams)
        // tag the VCF-haplotagged BAM when there is one: its HP/PS give the agreement table, then get replaced
        // (its duplicate-flagged reads were not mapped, so they come out without HP); else the filtered BAM
        ASM_TAG(HIPHAP.out.assignments, params.haplotag ? HAPLOTAG.out.bam.map { c, b, i -> [b, i] } : ch_bam)
        ch_asm_files = HIPHAP.out.by_length.mix(HIPHAP.out.hapq, ASM_TAG.out.bins, ASM_TAG.out.agreement,
                                                ASM_TAG.out.cells)
    } else {
        ch_asm_files = Channel.empty()
    }

    // ---------------------------------------------------------------- 8. optional single-cell allele counts
    if (params.barcodes) {
        CELLSNP(ch_ht_vcf, ch_bam_in, file(params.barcodes, checkIfExists: true))
        ASCAT_TABLES(CELLSNP.out.dir)
        ch_cell_qc = ASCAT_TABLES.out.qc
    } else {
        ch_cell_qc = Channel.empty()
    }

    // ---------------------------------------------------------------- 9. report
    def filters = mode == 'tumor_only' ?
        [min_qual: 0, min_dp: params.min_dp, min_vaf: params.tumor_min_vaf, max_vaf: params.tumor_max_vaf, labels: labels] :
        [min_qual: params.min_qual, min_dp: params.min_dp, min_vaf: params.min_vaf, max_vaf: params.max_vaf]
    def run_info = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson([
        sample: params.sample, bam: params.bam, ref: params.ref, mode: mode,
        normal_bam: params.normal_bam, normal_sample: params.normal_bam ? normal_id : null,
        variant_calls: caller.toString(),
        platform: params.platform, drop_duplicates: params.drop_duplicates, chroms: chroms, combos: combos, hybrid_merge: params.hybrid_merge,
        haplotag_combo: params.haplotag ? ht_combo : null, haplotag_tool: params.haplotag_tool,
        haplotag_bin_mb: params.haplotag_bin_mb, asm_min_hapq: params.asm_min_hapq,
        somatic_haplotag: do_lps ? 'LongPhase-S' : null,
        truth: params.hap1 ? "dipcall: ${params.hap1} + ${params.hap2}".toString() : params.truth_vcf,
        filters: filters,
        version: workflow.manifest.version, run_name: workflow.runName, started: workflow.start.toString()
    ]))

    ch_report_files = ch_het_out.funnel
        .mix(ch_het_out.calls, ch_het_out.kept)
        .mix(CONCAT_PHASED.out.stats.flatMap { id, s, b -> [s, b] })
        .mix(COMPARE_READS_FINAL.out.tsv.flatMap { id, t, b -> [t, b] })
        .mix(ch_orientation, ch_junctions, ch_ht_counts, ch_cell_qc, ch_dup_tsv, ch_truth_files, ch_asm_files,
             ch_lpto_files, ch_lps_files)
        .collect()

    REPORT(ch_report_files, fai, run_info, filters)
}

