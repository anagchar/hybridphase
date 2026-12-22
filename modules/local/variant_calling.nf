/*
 * Variant calling, three modes:
 *   normal        Clair3 on the BAM                       -> FILTER_HET_SNPS
 *   tumor-only    ClairS-TO on the tumor BAM               -> FILTER_TUMOR_GERMLINE (NonSomatic / Verdict_Germline)
 *   tumor+normal  Clair3 on the normal BAM -> FILTER_HET_SNPS; ClairS on tumor + normal for somatic calls
 */

process CLAIR3 {
    tag "${sample}"
    label 'clair3'
    publishDir "${params.outdir}/${params.sample}/01_variant_calling/clair3", mode: 'copy',
        saveAs: { it.endsWith('.vcf.gz') || it.endsWith('.tbi') || it.endsWith('.log') ? file(it).name : null }

    input:
    tuple val(sample), path(bam), path(bai)
    tuple path(ref), path(fai)
    path model_dir

    output:
    tuple val(sample), path("clair3/merge_output.vcf.gz"), path("clair3/merge_output.vcf.gz.tbi"), emit: vcf
    path "clair3/run_clair3.log", optional: true, emit: log

    script:
    def platform = params.platform == 'hifi' ? 'hifi' : 'ont'
    def model    = "${model_dir}/${params.clair3_model}"
    """
    # Clair3 checks for this variable inside the container
    export CONDA_PREFIX=/opt

    /opt/bin/run_clair3.sh \\
        --bam_fn=${bam} \\
        --ref_fn=${ref} \\
        --threads=${task.cpus} \\
        --platform=${platform} \\
        --model_path=\$(readlink -f ${model}) \\
        --sample_name=${sample} \\
        --output=\$PWD/clair3 \\
        ${params.clair3_args}
    """
}

process FILTER_HET_SNPS {
    tag "${sample}"
    label 'light'
    publishDir "${params.outdir}/${params.sample}/01_variant_calling", mode: 'copy'

    input:
    tuple val(sample), path(vcf), path(tbi)

    output:
    tuple val(sample), path("germline_het_snps.vcf.gz"), path("germline_het_snps.vcf.gz.tbi"), emit: vcf
    path "qc/het_funnel.tsv",          emit: funnel
    path "qc/het_calls.tsv.gz",        emit: calls
    path "qc/het_kept.tsv.gz",         emit: kept
    path "qc/01_germline_het_snps.stats", emit: stats

    script:
    def vaf = "(FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]))"
    """
    mkdir -p qc
    bcftools view -v snps -m2 -M2 -f PASS ${vcf} -Oz -o pass_snps.vcf.gz
    tabix -p vcf pass_snps.vcf.gz

    bcftools filter -i 'GT="het" && QUAL>=${params.min_qual} && FORMAT/DP>=${params.min_dp} && ${vaf} >= ${params.min_vaf} && ${vaf} <= ${params.max_vaf}' \\
        pass_snps.vcf.gz -Oz -o germline_het_snps.vcf.gz
    tabix -f -p vcf germline_het_snps.vcf.gz
    bcftools stats germline_het_snps.vcf.gz > qc/01_germline_het_snps.stats

    # numbers for the report
    {
      printf "step\\tn\\n"
      printf "all_records\\t%s\\n"            \$(bcftools view -H ${vcf} | wc -l)
      printf "pass\\t%s\\n"                   \$(bcftools view -H -f PASS ${vcf} | wc -l)
      printf "pass_biallelic_snps\\t%s\\n"    \$(bcftools view -H pass_snps.vcf.gz | wc -l)
      printf "het\\t%s\\n"                    \$(bcftools view -H -i 'GT="het"' pass_snps.vcf.gz | wc -l)
      printf "hom_alt\\t%s\\n"                \$(bcftools view -H -i 'GT="AA"' pass_snps.vcf.gz | wc -l)
      printf "het_kept\\t%s\\n"               \$(bcftools view -H germline_het_snps.vcf.gz | wc -l)
    } > qc/het_funnel.tsv

    # every PASS het SNP with the values used by the filter (for the QC plots)
    bcftools query -i 'GT="het"' -f '%CHROM\\t%POS\\t%QUAL\\t[%DP]\\t[%AD{0}]\\t[%AD{1}]\\n' pass_snps.vcf.gz \\
        | awk 'BEGIN{OFS="\\t"; print "chrom","pos","qual","dp","ad_ref","ad_alt"} {print}' | gzip > qc/het_calls.tsv.gz
    bcftools query -f '%CHROM\\t%POS\\n' germline_het_snps.vcf.gz \\
        | awk 'BEGIN{OFS="\\t"; print "chrom","pos"} {print}' | gzip > qc/het_kept.tsv.gz

    rm -f pass_snps.vcf.gz*
    """
}

/*
 * lrsinglecell (IntGenomicsLab) DNA BAMs have duplicates FLAGGED (0x400), not removed.
 * Clair3 counts flagged reads, so drop them before calling / phasing.
 * The original BAM (flags kept) is the one that gets haplotagged.
 * Runs once per BAM (the tumor and, in tumor+normal mode, the normal).
 */
process DROP_DUPLICATES {
    tag "${id}"
    label 'phase'

    input:
    tuple val(id), path(bam, stageAs: 'in/*'), path(bai, stageAs: 'in/*')

    output:
    tuple val(id), path("${id}.nodup.bam"), path("${id}.nodup.bam.bai"), emit: bam
    path "${id}.duplicates.tsv", emit: stats

    script:
    """
    samtools view -@ ${task.cpus} -b -F 0x400 -o ${id}.nodup.bam ${bam}
    samtools index -@ ${task.cpus} ${id}.nodup.bam
    printf "reads\\tn\\nall_primary\\t%s\\nduplicate_flagged\\t%s\\n" \\
        \$(samtools view -@ ${task.cpus} -c -F 0x904 ${bam}) \\
        \$(samtools view -@ ${task.cpus} -c -F 0x904 -f 0x400 ${bam}) > ${id}.duplicates.tsv
    """
}

/*
 * ClairS-TO (tumor-only somatic caller). Its snv.vcf.gz also carries the germline calls, labelled two ways:
 *   FILTER=NonSomatic          site in a panel of normals (gnomAD, dbSNP, 1000G PoN, CoLoRSdb); INFO PoN_1..4
 *   INFO/Verdict_Germline      Verdict (ASCAT-style purity / copy-number fit on the tumor) calls it germline;
 *                              Verdict only looks at PASS calls and sets FILTER to LowQual for these
 * Somatic calls stay FILTER=PASS (INFO Verdict_Somatic / Verdict_SubclonalSomatic when Verdict ran).
 */
process CLAIRS_TO {
    tag "${sample}"
    label 'clairs_to'
    publishDir "${params.outdir}/${params.sample}/01_variant_calling/clairs_to", mode: 'copy',
        saveAs: { it.endsWith('.vcf.gz') || it.endsWith('.tbi') || it.endsWith('.log') ? file(it).name : it.startsWith('verdict/') ? it : null }

    input:
    tuple val(sample), path(bam), path(bai)
    tuple path(ref), path(fai)

    output:
    tuple val(sample), path("clairs_to/snv.vcf.gz"), path("clairs_to/snv.vcf.gz.tbi"), emit: vcf
    path "clairs_to/indel.vcf.gz*", optional: true, emit: indel
    path "clairs_to/run_clairs_to.log", optional: true, emit: log
    path "verdict/*", optional: true, emit: verdict

    script:
    // no --sample_name: ClairS-TO then renames its outputs to snv_<sample>.vcf.gz
    """
    /opt/bin/run_clairs_to \\
        --tumor_bam_fn ${bam} \\
        --ref_fn ${ref} \\
        --threads ${task.cpus} \\
        --platform ${params.clairsto_platform} \\
        --output_dir \$PWD/clairs_to \\
        --conda_prefix ${params.clairsto_conda_prefix} \\
        ${params.clairsto_args}
    [ -f clairs_to/snv.vcf.gz.tbi ] || tabix -f -p vcf clairs_to/snv.vcf.gz

    # Verdict's purity / ploidy and copy-number segments (a first CNA estimate); it is switched off with only a
    # warning when its resources are missing, so say so in the task log
    mkdir -p verdict
    if [ -d clairs_to/tmp/cna_output ]; then
        find clairs_to/tmp/cna_output -maxdepth 1 -type f \\( -name '*.txt' -o -name '*.tsv' \\) -size -100M -exec cp {} verdict/ \\;
    fi
    if grep -q "DISABLE APPLYING VERDICT: True" clairs_to/run_clairs_to.log 2>/dev/null; then
        echo "WARNING: ClairS-TO ran without Verdict: only FILTER=NonSomatic marks germline calls" >&2
    fi
    """
}

/*
 * Tumor-only: germline SNPs from the ClairS-TO VCF. Copy-number changes move germline hets away from VAF 0.5,
 * so the VAF window is wide (--tumor_min_vaf / --tumor_max_vaf). ClairS-TO genotypes are somatic-style, so the
 * kept SNPs are written as plain 0/1 PASS records for the phasers.
 */
process FILTER_TUMOR_GERMLINE {
    tag "${sample}"
    label 'light'
    publishDir "${params.outdir}/${params.sample}/01_variant_calling", mode: 'copy'

    input:
    tuple val(sample), path(vcf), path(tbi)

    output:
    tuple val(sample), path("germline_het_snps.vcf.gz"), path("germline_het_snps.vcf.gz.tbi"), emit: vcf
    tuple val(sample), path("somatic_pass.vcf.gz"), path("somatic_pass.vcf.gz.tbi"), emit: somatic
    path "qc/het_funnel.tsv",          emit: funnel
    path "qc/het_calls.tsv.gz",        emit: calls
    path "qc/het_kept.tsv.gz",         emit: kept
    path "qc/01_germline_het_snps.stats", emit: stats

    script:
    def vaf    = "(FORMAT/AD[0:1]/(FORMAT/AD[0:0]+FORMAT/AD[0:1]))"
    def labels = []
    if (params.tumor_germline_labels.toString().contains('nonsomatic')) labels << 'FILTER="NonSomatic"'
    if (params.tumor_germline_labels.toString().contains('verdict'))    labels << 'INFO/Verdict_Germline=1'
    def sel = labels.join(' || ')
    """
    mkdir -p qc
    bcftools view -i '${sel}' ${vcf} -Oz -o germline_labelled.vcf.gz
    bcftools view -v snps -m2 -M2 germline_labelled.vcf.gz -Oz -o germline_snps.vcf.gz
    tabix -p vcf germline_snps.vcf.gz

    # kept SNPs as clean het records: FILTER PASS, GT 0/1, no ClairS-TO INFO
    bcftools filter -i 'FORMAT/DP>=${params.min_dp} && ${vaf} >= ${params.tumor_min_vaf} && ${vaf} <= ${params.tumor_max_vaf}' \\
        germline_snps.vcf.gz -Ov \\
      | bcftools annotate -x INFO -Ov - \\
      | bcftools annotate -x '^FORMAT/GT,FORMAT/DP,FORMAT/AD,FORMAT/AF' -Ov - \\
      | awk 'BEGIN{FS=OFS="\\t"} /^#/ {print; next} {\$7="PASS"; n=split(\$10,a,":"); a[1]="0/1"; s=a[1]; for(i=2;i<=n;i++) s=s":"a[i]; \$10=s; print}' \\
      | bcftools view -Oz -o germline_het_snps.vcf.gz -
    tabix -f -p vcf germline_het_snps.vcf.gz
    bcftools stats germline_het_snps.vcf.gz > qc/01_germline_het_snps.stats

    # somatic calls (PASS) for reference
    bcftools view -f PASS ${vcf} -Oz -o somatic_pass.vcf.gz
    tabix -f -p vcf somatic_pass.vcf.gz

    # numbers for the report (germline_labelled: tumor-only funnel)
    {
      printf "step\\tn\\n"
      printf "all_records\\t%s\\n"             \$(bcftools view -H ${vcf} | wc -l)
      printf "germline_labelled\\t%s\\n"       \$(bcftools view -H germline_labelled.vcf.gz | wc -l)
      printf "nonsomatic\\t%s\\n"              \$(bcftools view -H -i 'FILTER="NonSomatic"' ${vcf} | wc -l)
      printf "verdict_germline\\t%s\\n"        \$(bcftools view -H -i 'INFO/Verdict_Germline=1' ${vcf} | wc -l)
      printf "germline_biallelic_snps\\t%s\\n" \$(bcftools view -H germline_snps.vcf.gz | wc -l)
      printf "het_kept\\t%s\\n"                \$(bcftools view -H germline_het_snps.vcf.gz | wc -l)
      printf "somatic_pass\\t%s\\n"            \$(bcftools view -H somatic_pass.vcf.gz | wc -l)
    } > qc/het_funnel.tsv

    # every germline-labelled SNP with the values used by the filter (for the QC plots)
    bcftools query -f '%CHROM\\t%POS\\t%QUAL\\t[%DP]\\t[%AD{0}]\\t[%AD{1}]\\n' germline_snps.vcf.gz \\
        | awk 'BEGIN{OFS="\\t"; print "chrom","pos","qual","dp","ad_ref","ad_alt"} {print}' | gzip > qc/het_calls.tsv.gz
    bcftools query -f '%CHROM\\t%POS\\n' germline_het_snps.vcf.gz \\
        | awk 'BEGIN{OFS="\\t"; print "chrom","pos"} {print}' | gzip > qc/het_kept.tsv.gz

    rm -f germline_labelled.vcf.gz germline_snps.vcf.gz*
    """
}

/*
 * Tumor + normal: ClairS somatic calls. Germline calls come from the pipeline's own Clair3 run on the normal
 * (--normal_vcf_fn), so the normal is not called twice. ClairS still runs Clair3 on the tumor to phase it.
 */
process CLAIRS {
    tag "${sample}"
    label 'clairs'
    publishDir "${params.outdir}/${params.sample}/01_variant_calling/clairs", mode: 'copy',
        saveAs: { it.endsWith('.vcf.gz') || it.endsWith('.tbi') || it.endsWith('.log') ? file(it).name : null }

    input:
    tuple val(sample), path(tbam, stageAs: 'tumor/*'), path(tbai, stageAs: 'tumor/*')
    tuple val(normal), path(nbam, stageAs: 'normal/*'), path(nbai, stageAs: 'normal/*')
    tuple val(nvcf_id), path(nvcf, stageAs: 'normal_vcf/*'), path(ntbi, stageAs: 'normal_vcf/*')
    tuple path(ref), path(fai)

    output:
    tuple val(sample), path("clairs/output.vcf.gz"), path("clairs/output.vcf.gz.tbi"), emit: vcf   // SNVs
    path "clairs/indel.vcf.gz*", optional: true, emit: indel
    path "clairs/run_clairs.log", optional: true, emit: log

    script:
    """
    /opt/bin/run_clairs \\
        --tumor_bam_fn ${tbam} \\
        --normal_bam_fn ${nbam} \\
        --normal_vcf_fn \$PWD/${nvcf} \\
        --ref_fn ${ref} \\
        --threads ${task.cpus} \\
        --platform ${params.clairs_platform} \\
        --sample_name ${sample} \\
        --output_dir \$PWD/clairs \\
        --conda_prefix ${params.clairs_conda_prefix} \\
        ${params.clairs_args}
    [ -f clairs/output.vcf.gz.tbi ] || tabix -f -p vcf clairs/output.vcf.gz
    """
}
