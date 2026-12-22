/*
 * Tumor-aware phasing tools of the LongPhase family
 *   LongPhase-TO  tumor-only: somatic recalibration, LOH, LOH-aware phasing of germline + somatic alleles,
 *                 purity / ploidy (PURPLE port). Used here as a read phaser (--read_phaser longphase_to).
 *   LongPhase-S   tumor + normal: somatic haplotagging of the tumor BAM with the phased normal VCF, purity.
 */

// ClairS-TO model -> LongPhase-TO -c (only _ss / _ssrs ClairS-TO models are supported)
def longphaseToCaller() {
    if (params.longphase_to_caller) return params.longphase_to_caller
    def p = params.clairsto_platform.toString()
    if (p.endsWith('_ssrs')) return 'clairs_to_ssrs'
    if (p.endsWith('_ss'))   return 'clairs_to_ss'
    return null
}

/*
 * One genome-wide run: PURPLE needs every chromosome, and LOH segments span read blocks.
 * Input: the raw ClairS-TO VCF (LongPhase-TO reads its FILTER labels itself: PASS = somatic,
 * NonSomatic = panel of normals, anything else = germline), not the germline selection.
 */
process LONGPHASE_TO {
    tag "${sample}"
    label 'longphase_to'
    publishDir "${params.outdir}/${params.sample}/02_read_phasing/longphase_to", mode: 'copy'

    input:
    tuple val(sample), path(snv), path(snv_tbi)
    path indel, stageAs: 'indel/*'          // [indel.vcf.gz, .tbi] or [] (used with --longphase_to_indels)
    tuple path(bam), path(bai)
    tuple path(ref), path(fai)

    output:
    tuple val(sample), path("${sample}.longphase_to.vcf.gz"), path("${sample}.longphase_to.vcf.gz.tbi"), emit: vcf
    path "${sample}.longphase_to_LOH.bed", optional: true, emit: loh
    path "purple", optional: true, emit: purple
    path "${sample}.longphase_to.log", emit: log

    script:
    """
    INDELS=""
    if ${params.longphase_to_indels ? 'true' : 'false'} && [ -f indel/indel.vcf.gz ]; then
        [ -f indel/indel.vcf.gz.tbi ] || tabix -p vcf indel/indel.vcf.gz
        bcftools concat -a ${snv} indel/indel.vcf.gz -Oz -o calls.vcf.gz
        INDELS="--indels"
    else
        cp ${snv} calls.vcf.gz
    fi

    longphase-to phase \\
        -s calls.vcf.gz \\
        -b ${bam} \\
        -r ${ref} \\
        -c ${longphaseToCaller()} \\
        -t ${task.cpus} \\
        -o ${sample}.longphase_to \\
        --loh \$INDELS \\
        --purple-output-dir purple --purple-sample ${sample} \\
        ${params.longphase_to_args} \\
        > ${sample}.longphase_to.log 2>&1

    bcftools sort ${sample}.longphase_to.vcf -Oz -o ${sample}.longphase_to.vcf.gz
    tabix -f -p vcf ${sample}.longphase_to.vcf.gz
    rm -f ${sample}.longphase_to.vcf calls.vcf.gz
    """
}

/*
 * Genome-wide LongPhase-TO phase -> one read-block VCF per chromosome on the shared germline het SNP set
 */
process LONGPHASE_TO_BLOCKS {
    tag "${sample}"
    label 'light'
    publishDir "${params.outdir}/${params.sample}/02_read_phasing/longphase_to", mode: 'copy',
        saveAs: { f -> f.endsWith('summary.tsv') ? f : null }

    input:
    tuple val(sample), path(phased), path(phased_tbi)
    tuple path(het_vcf), path(het_tbi)
    path loh, stageAs: 'loh/*'
    path purple, stageAs: 'purple_in/*'
    val chroms

    output:
    tuple path("blocks/*.vcf.gz"), path("blocks/*.vcf.gz.tbi"), emit: vcfs
    path "longphase_to_summary.tsv", emit: summary
    path "longphase_to_LOH.bed", optional: true, emit: loh

    script:
    """
    LOH=\$(ls loh/*.bed 2>/dev/null | head -1 || true)
    PURPLE=\$(ls -d purple_in/* 2>/dev/null | head -1 || true)
    longphase_to_blocks.py --phased ${phased} --snps ${het_vcf} --chroms ${chroms.join(',')} --outdir blocks \\
        --summary longphase_to_summary.tsv \${LOH:+--loh-bed \$LOH} \${PURPLE:+--purple-dir \$PURPLE}
    if [ -n "\$LOH" ]; then cp \$LOH longphase_to_LOH.bed; fi
    """
}

/*
 * Tumor + normal: LongPhase-S somatic haplotagging. Germline haplotypes come from the phased normal VCF (the
 * pipeline's final hybrid VCF); ClairS somatic SNVs (+ indels) give the somatic sub-haplotypes:
 *   HP:Z:1 / 2      germline haplotype            HP:Z:1-1 / 2-1  somatic, derived from haplotype 1 / 2
 *   HP:Z:3          somatic, not derivable from a germline haplotype
 * The tags are strings (HP:Z), unlike the integer HP:i of the germline haplotagged BAM in 05_haplotag.
 */
process LONGPHASE_S {
    tag "${combo}"
    label 'haplotag'
    publishDir "${params.outdir}/${params.sample}/05_haplotag/somatic", mode: 'copy'

    input:
    tuple val(combo), path(phased, stageAs: 'phased/*'), path(phased_tbi, stageAs: 'phased/*')
    tuple val(normal), path(nbam, stageAs: 'normal/*'), path(nbai, stageAs: 'normal/*')
    tuple path(tbam, stageAs: 'tumor/*'), path(tbai, stageAs: 'tumor/*')
    path somatic, stageAs: 'somatic/*'      // ClairS output.vcf.gz (SNVs), indel.vcf.gz (+ .tbi)
    tuple path(ref), path(fai)

    output:
    tuple val(combo), path("${params.sample}.somatic_haplotagged.bam"), path("${params.sample}.somatic_haplotagged.bam.bai"), emit: bam
    path "${params.sample}.somatic_haplotagged_purity.out", optional: true, emit: purity
    path "${params.sample}.somatic_haplotagged_sc.vcf.gz", optional: true, emit: vcf
    path "somatic_haplotag_counts.tsv", emit: counts
    path "${params.sample}.somatic_haplotagged.log"

    script:
    def out = "${params.sample}.somatic_haplotagged"
    """
    # tumor SNVs + indels in one VCF; LongPhase-S reads plain VCF
    for v in somatic/output.vcf.gz somatic/indel.vcf.gz; do
        if [ -f \$v ] && [ ! -f \$v.tbi ]; then tabix -p vcf \$v; fi
    done
    if [ -f somatic/indel.vcf.gz ]; then
        bcftools concat -a somatic/output.vcf.gz somatic/indel.vcf.gz -Ov -o tumor_somatic.vcf
    else
        bcftools view somatic/output.vcf.gz -Ov -o tumor_somatic.vcf
    fi
    bcftools view ${phased} -Ov -o phased_normal.vcf

    longphase-s somatic_haplotag \\
        -s phased_normal.vcf \\
        -b ${nbam} \\
        --tumor-snv-file tumor_somatic.vcf \\
        --tumor-bam-file ${tbam} \\
        -r ${ref} \\
        -t ${task.cpus} \\
        -o ${out} \\
        --tagSupplementary -q ${params.longphase_s_min_mapq} \\
        --output-somatic-vcf \\
        ${params.longphase_s_args} \\
        > ${out}.log 2>&1
    samtools index -@ ${task.cpus} ${out}.bam
    if [ -f ${out}_sc.vcf ]; then
        bcftools sort ${out}_sc.vcf -Oz -o ${out}_sc.vcf.gz && rm -f ${out}_sc.vcf
    fi

    # primary reads per HP:Z tag (0 = untagged) for the report
    samtools view -@ ${task.cpus} -F 0x904 ${out}.bam \\
      | awk -F'\\t' '{ hp = "0"; for (i = 12; i <= NF; i++) if (substr(\$i, 1, 5) == "HP:Z:" || substr(\$i, 1, 5) == "HP:i:") { hp = substr(\$i, 6); break }
                      n[hp]++ }
                    END { print "hp\\treads"; for (k in n) print k "\\t" n[k] }' > somatic_haplotag_counts.tsv
    rm -f tumor_somatic.vcf phased_normal.vcf
    """
}
