# hybridphase

Nextflow pipeline for **hybrid phasing of long-read data** (normal, tumor-only or tumor + normal): read-based phase blocks
(WhatsHap or LongPhase; LongPhase-TO for tumor-only, LongPhase-S for tumor + normal) are joined into chromosome-scale haplotypes with a population
reference panel (SHAPEIT4 or Beagle). Then the BAM is haplotagged and a **truth-free QC
report** is written.

![hybridphase tube map](assets/hybridphase_tube_map.png)

## Quick start

```bash
nextflow run main.nf -profile vsc_mindwell \
    --sample COLO829BL --bam COLO829BL.bam --ref GRCh38.fasta \
    --clair3_model_dir /path/to/clair3_models --clair3_model r1041_e82_400bps_sup_v520 \
    --clair3_container hkubal-clair3_v2.0.0.sif --phasing_container hybridphase.sif \
    --read_phaser whatshap --pop_phaser shapeit4
```

or with a params file: `examples/colo829bl.params.yaml`, submitted as a head job with
`examples/submit_vsc.slurm`. Use `-resume` after a failure.

Skip the variant caller with an existing VCF: `--vcf merge_output.vcf.gz` (Clair3; in tumor-only mode the
ClairS-TO `snv.vcf.gz`; in tumor + normal mode the Clair3 VCF of the normal).

## Variant calling modes

Phasing needs germline heterozygous SNPs. Which BAMs you give sets the mode, and the mode sets the variant caller and
the read phaser. From population phasing (SHAPEIT4) onwards every mode is the same.

| mode | how to run | variant calling → germline het SNPs | read phaser (`--read_phaser`) | haplotagged | somatic calls |
|---|---|---|---|---|---|
| normal (default) | `--bam normal.bam` | Clair3, PASS het, VAF 0.25–0.75 | WhatsHap (default) and/or LongPhase | `--bam` | – |
| tumor-only | `--bam tumor.bam --sample_type tumor` | ClairS-TO calls labelled germline, VAF 0.05–0.95 | **LongPhase-TO** on the tumor reads | tumor | ClairS-TO `PASS` |
| tumor + normal | `--bam tumor.bam --normal_bam normal.bam` | Clair3 **on the normal** (germline) + ClairS (somatic), PASS het, VAF 0.25–0.75 | **LongPhase-S** `phase` on the normal reads | **tumor** (+ somatic haplotags with **LongPhase-S**) | ClairS (`--somatic_calling`) |

`--read_phaser` can be left out: it defaults to the phaser of the mode, and a phaser of another mode stops the run.

**Tumor-only.** [ClairS-TO](https://github.com/HKU-BAL/ClairS-TO) is a somatic caller, but its `snv.vcf.gz` also
keeps the germline calls and labels them in two ways:
- `FILTER=NonSomatic`: the site is in a panel of normals (gnomAD AF ≥ 0.001, dbSNP, 1000G PoN, CoLoRSdb)
- `INFO/Verdict_Germline`: Verdict fits purity and copy number on the tumor (an ASCAT re-implementation) and finds
  the allele frequency fits germline. Verdict only looks at `PASS` calls and sets these to `FILTER=LowQual`.

`FILTER_TUMOR_GERMLINE` keeps biallelic SNPs with either label (`--tumor_germline_labels nonsomatic,verdict`), depth
≥ `--min_dp` and VAF in `--tumor_min_vaf`–`--tumor_max_vaf` (0.05–0.95). The window is wide because copy-number
changes move germline hets away from 0.5. ClairS-TO QUAL is a somatic score, so it is not filtered on. The kept
SNPs are written as plain `0/1` `PASS` records for the phasers. Two limits to keep in mind:
- in complete LOH a germline het is at VAF ≈ 1 and looks homozygous, so those regions have no het SNPs (true of
  every tumor-only method)
- ClairS-TO switches Verdict off with only a warning when its copy-number resources or `alleleCounter` are missing
  from the container; then only panel-of-normals sites are used. The report says so (no `Verdict_Germline` calls),
  and the task log prints a warning. Verdict's purity / ploidy and segments are copied to
  `01_variant_calling/clairs_to/verdict/`.

**LongPhase-TO (tumor-only read phaser).** [LongPhase-TO](https://github.com/CCU-Bioinformatics-Lab/longphase-to)
phases the tumor from the **raw** ClairS-TO calls (it reads their `FILTER` itself: `PASS` = somatic, `NonSomatic` =
panel of normals, anything else = germline). In one genome-wide run it recalibrates the somatic calls, finds LOH from
the depletion of het sites, phases germline and somatic alleles together (reads at LOH boundaries carry the retained
haplotype across the LOH), and fits tumor DNA fraction and ploidy with a built-in PURPLE port. Here it is a read
phaser like WhatsHap and LongPhase: `bin/longphase_to_blocks.py` gives each germline het SNP of the run its
LongPhase-TO phase (`0|1` / `1|0` + `PS`), so all phasers work on the same SNPs, and the blocks go through SHAPEIT4 and
the hybrid merge as usual. Notes:
- it needs ClairS-TO calls from an `_ss` or `_ssrs` model, so `--clairsto_platform` now defaults to
  `ont_r10_dorado_sup_5khz_ssrs` (the `-c` option is derived from it; or set `--longphase_to_caller`)
- PURPLE purity / ploidy need GRCh38; without it LongPhase-TO falls back to its built-in purity estimate
- `--longphase_to_indels` also gives it the ClairS-TO indels; `--longphase_to_args` passes options through
  (e.g. `--purity 0.6`, or `--methyl-xgb` for BAMs with MM/ML tags)
- outputs in `02_read_phasing/longphase_to/`: the full phased VCF (germline + somatic haplotypes in `GT`/`GT2`/`GT3`,
  `##tumor_purity` in the header), `<sample>.longphase_to_LOH.bed`, `purple/` tables; the report shows purity,
  ploidy and the LOH segments

**Tumor + normal.** The normal is diploid, so its germline hets are called cleanly, including those inside the
tumor's LOH regions. They are phased with the normal reads by `longphase-s phase` (LongPhase-S's germline phasing,
based on LongPhase 2.0, per chromosome like the other read phasers) and the tumor BAM is haplotagged with the result, so
allelic imbalance in the tumor shows up in the H1 fraction along the genome and in the single-cell allele counts.
[ClairS](https://github.com/HKU-BAL/ClairS) adds somatic calls; it gets the normal's Clair3 VCF
(`--normal_vcf_fn`), so the normal is not called twice. Both BAMs go through the duplicate filter; the normal is
named `--normal_sample` (default `<sample>_normal`).

**LongPhase-S (tumor + normal, `--somatic_haplotag`, on by default with ClairS).**
[LongPhase-S](https://github.com/CCU-Bioinformatics-Lab/longphase-s) `somatic_haplotag` takes the phased normal VCF
(the final hybrid VCF of `--haplotag_combo`), the normal BAM, the ClairS SNVs + indels and the tumor BAM. It
estimates tumor purity, recalibrates the somatic calls and tags every tumor read with its germline or somatic
sub-haplotype: `HP:Z:1` / `HP:Z:2` (germline), `HP:Z:1-1` / `HP:Z:2-1` (somatic, derived from haplotype 1 / 2),
`HP:Z:3` (somatic, not derivable). These are **string** tags, so this BAM sits next to the usual integer-`HP:i`
haplotagged BAM in `05_haplotag/somatic/`, with the purity estimate and the recalibrated somatic VCF.

## Containers

| step | container |
|---|---|
| Clair3 | `hkubal/clair3:v2.0.0` (`--clair3_container`, a local `.sif` works) |
| ClairS-TO (tumor-only) | `hkubal/clairs-to:latest` (`--clairsto_container`; only `latest` is published, so pull it once into a `.sif`) |
| ClairS (tumor + normal) | `hkubal/clairs:latest` (`--clairs_container`; same) |
| LongPhase-TO, LongPhase-S | in `containers/hybridphase.def` (LongPhase-TO 1.2.0 release binary with its PURPLE resources, LongPhase-S built from a pinned commit): rebuild `hybridphase.sif` |
| everything else | `containers/hybridphase.def` → `apptainer build hybridphase.sif containers/hybridphase.def` |

The phasing container has bcftools, WhatsHap, LongPhase, SHAPEIT4, Beagle, cellsnp-lite,
R and python (pysam, pandas, matplotlib), plus the 1kGP high-coverage panel and genetic maps
baked into `/opt/ref_data`. Build it once on the cluster
(the panel and map source paths are set in its `%files` section).

To use a panel outside the container: `--panel_dir`, `--panel_name '{chr}.bcf'`, `--map_dir`,
`--map_name`, and add the folders to `--extra_binds`.

## Methods

**Read phasers** (`--read_phaser`, per chromosome)
- `whatshap`: `whatshap phase --ignore-read-groups`
- `longphase`: `longphase phase --ont` (or `--pb` with `--platform hifi`)
- `longphase_to` (tumor-only, default there): LongPhase-TO on the ClairS-TO calls, genome-wide, see *Variant calling modes*
- `longphase_s` (tumor + normal, default there): `longphase-s phase` of the normal het SNPs with the normal reads

**Population phasers** (`--pop_phaser`, per chromosome)
- `shapeit4`: `--use-PS 0.001 --sequencing`. Read blocks are soft constraints with an expected error rate of
  0.001: SHAPEIT4 keeps them unless the panel confidently disagrees, and links them with the panel.
- `beagle` (🚧 **under development**, tested on simulated data only): Beagle 5 with `impute=false`. Beagle ignores
  phase sets, so it phases the het SNPs from the panel alone (one run per chromosome, shared by all read
  phasers); the reads come in at the merge step below.
- `none`: read blocks only.

Normally you pick one of each (default: the mode's read phaser + SHAPEIT4). A comma-separated list runs several
combinations side by side, e.g. to try them on a new data type.

**Hybrid merge** (`--hybrid_merge`)
- `orient` (default): `bin/hybrid_merge.py` flips each read block as a whole to the majority orientation of
  the population phase at the SNPs both share (≥ `--orient_min_snps`). SNPs outside the panel keep their
  read phase, panel SNPs outside read blocks take the population phase. Like SHAPEIT4's `--use-PS`, read
  blocks are soft constraints (`--read_block_error`, default = `--shapeit4_use_ps`): along each block the
  agree/disagree pattern is decoded with a two-state model, and where a long enough run of SNPs confidently
  disagrees with the population phase (a likely read switch error) the block is split and the parts are
  oriented separately. Single disagreeing SNPs never split a block. `--read_block_error 0` keeps every read
  block intact. This works the same way for WhatsHap and LongPhase, and for SHAPEIT4 and Beagle.
- `whatshap`: `whatshap phase` with the reads and the population VCF as an
  extra pseudo-read. With LongPhase as read phaser this re-phases the reads with WhatsHap.

**Haplotagging**: `whatshap haplotag` (default) or `longphase haplotag` (`--haplotag_tool`) with the first
combination, or the one given with `--haplotag_combo whatshap_shapeit4`.

**Optional single-cell step**: with `--barcodes`, cellsnp-lite on the phased SNPs and per-cell ASCAT.sc
allele count tables (bash steps 4–5).

## Truth-free QC report

`<outdir>/<sample>/04_qc/phasing_report.html` is one self-contained page (figures in `figures/`, data in
`tables/`). There is no truth set, so it uses what can be checked from the data itself:

| section | what it shows |
|---|---|
| Variant calling | filter funnel, VAF / depth / QUAL distributions with the thresholds, het SNP density per chromosome (low = LOH or low coverage) |
| Completeness | % het SNPs phased and block N50 per chromosome, read-only vs hybrid; read block length distribution |
| Read blocks vs population | ideogram of read blocks coloured by how well the population phase agrees with them; orientation success vs block size; switches between read-only and final phasing |
| **Junction test** | masking benchmark (`bin/junction_test.py`): every read block with ≥ 10 SNPs is split in two, the population phaser re-joins the halves blind, and the reads say which way is right. Error rate per gap size, with the gap distribution of the real block junctions next to it |
| Haplotagged BAM | % reads H1 / H2 / untagged per chromosome; H1 read fraction in 1 Mb bins along the genome. Normal tissue sits at 0.5; CNAs / LOH move whole segments away from it, and switch errors show as jumps between mirrored levels |
| Assembly haplotagging | optional, see below: assignment per read length, H1 fraction along the genome, per-cell counts, agreement with the VCF-based haplotags |
| Assembly truth | optional, see below: accuracy against a truth from a diploid assembly |
| Single cells | covered SNPs and depth per cell (with `--barcodes`) |

## Optional: haplotagging with a haplotype-resolved assembly

> **🚧 Under development.** This part has only been tested on simulated data so far; options and outputs may change.

With `--hap1 / --hap2` (the two haplotype FASTAs of a diploid assembly of the same individual) the reads are
also tagged **directly from the assembly**, without variant calling or statistical phasing, using
[HipHap](https://github.com/jheinz27/hiphap) (Heinz, Marin, Meyerson & Li, bioRxiv 2026):

1. the primary reads left after the duplicate filter (`--drop_duplicates`) are extracted (`CB` / `UB` tags
   kept) and aligned with minimap2 to hap1 and to hap2 separately (contigs prefixed `h1_` / `h2_`)
2. HipHap compares the two alignments of every read and assigns it to the better-supported haplotype, with a
   Phred-scaled confidence, HapQ (0 = tie: the read crosses no difference between the haplotypes)
3. reads with HapQ ≥ `--asm_min_hapq` (default 20) get `HP:i` (1/2), `hq:i` (HapQ) and `ha:Z` (assembly contig)
   on the duplicate-filtered GRCh38 BAM (or the VCF-haplotagged BAM when there is one: its duplicate-flagged
   reads then carry no `HP`), which keeps `CB`, so it can go straight into ASCAT.sc with `hp_tag = "HP"`

This works for long-read BAMs and for BAMs with a mix of short and long fragments (single-cell DNA), although
short fragments are often ties. The report shows the assigned share per read length, the HapQ distribution,
the H1 fraction along the genome, per-cell H1/H2 counts when reads carry `CB`, and the per-read agreement
with the VCF-based haplotags. H1/H2 are consistent along a whole chromosome only if the assembly is phased
chromosome-wide (trio or Hi-C); otherwise per contig (`ha` tag). Turn it off with `--assembly_haplotag false`.

## Optional: benchmark against an assembly truth

The same `--hap1 / --hap2` also give a truth set (dipcall), against which every phased VCF of the run
(read-only and hybrid) is compared (`--assembly_truth false` to skip):

```bash
--hap1 asm.hap1.fa --hap2 asm.hap2.fa            # dipcall -> truth VCF + confident regions
--dipcall_args '-x hs38.PAR.bed'                 # male samples: PAR handling (path inside the dipcall container)
--truth_vcf truth.dip.vcf.gz --truth_bed truth.dip.bed   # or reuse an existing truth (dipcall skipped)
```

Only confident truth calls are used (inside the BED, unflagged), and `whatshap compare --only-snvs` is run per
VCF. The report gets an extra section: switch, long-range switch and flip counts, block-wise Hamming per
chromosome, and a mosaic of where each chromosome is phased like the truth or has its haplotypes swapped.

## Output

```
<outdir>/<sample>/
  01_variant_calling/   germline_het_snps.vcf.gz, filter QC (qc/)
    clair3/             Clair3 VCF (of the normal in tumor + normal mode)
    clairs_to/          tumor-only: ClairS-TO snv / indel VCFs, run log, verdict/ (purity, ploidy, segments);
                        somatic_pass.vcf.gz next to germline_het_snps.vcf.gz
    clairs/             tumor + normal: ClairS somatic VCFs (output.vcf.gz = SNVs, indel.vcf.gz)
  02_read_phasing/<read_phaser>/          <read>_reads.phased.vcf.gz + stats
    longphase_to/       tumor-only: LongPhase-TO phased VCF (germline + somatic), LOH BED, purple/, summary
  03_hybrid_phasing/<read>_<pop>/         <read>_<pop>.phased.vcf.gz, phases_for_ascat.vcf.gz, stats, reads-vs-final compare
  04_qc/                phasing_report.html, figures/, tables/, junction_test/, block_orientation/,
                        truth/ (optional: dipcall truth, whatshap compare per VCF)
  05_haplotag/          <sample>.<combo>.haplotagged.bam(.bai), haplotag list, haplotag_counts.tsv
    somatic/            tumor + normal: LongPhase-S somatic-haplotagged tumor BAM (HP:Z), purity, somatic VCF
    assembly/           <sample>.assembly_haplotagged.bam, <sample>.asm.bam (reads on hap1+hap2), per-read assignments,
                        per-cell H1/H2 counts (optional)
  06_single_cell/       cellsnp/, ascat_allele_counts/ (optional)
pipeline_info/          Nextflow timeline, report, trace, DAG
```

## Main parameters

| parameter | default | |
|---|---|---|
| `--drop_duplicates` | true | remove 0x400-flagged reads before calling / phasing |
| `--sample_type` | normal | `tumor`: tumor-only mode (ClairS-TO) |
| `--normal_bam` / `--normal_sample` | – / `<sample>_normal` | matched normal: tumor + normal mode |
| `--clairsto_platform` / `--clairs_platform` | `ont_r10_dorado_sup_5khz_ssrs` | ClairS-TO / ClairS model (`-p`), e.g. `ont_r10_dorado_sup_5khz_ss`, `hifi_revio_ssrs` |
| `--read_phaser` | per mode | normal: `whatshap` (or `longphase`, `whatshap,longphase`); tumor-only: `longphase_to`; tumor + normal: `longphase_s` |
| `--longphase_to_indels` / `--longphase_to_args` | false / – | LongPhase-TO with ClairS-TO indels / extra options |
| `--somatic_haplotag` | true | tumor + normal: LongPhase-S somatic haplotags (needs `--somatic_calling`) |
| `--tumor_germline_labels` | `nonsomatic,verdict` | which ClairS-TO labels count as germline |
| `--tumor_min_vaf / --tumor_max_vaf` | 0.05 / 0.95 | tumor-only VAF window |
| `--somatic_calling` | true | ClairS in tumor + normal mode |
| `--chroms` | `1-22` | e.g. `21,22` for a test |
| `--min_qual / --min_dp / --min_vaf / --max_vaf` | 20 / 15 / 0.25 / 0.75 | het SNP filter (tumor-only: `--min_dp` only) |
| `--shapeit4_use_ps` | 0.001 | |
| `--orient_min_snps` | 2 | |
| `--read_block_error` | = `--shapeit4_use_ps` | read blocks as soft constraints in the merge; 0 = keep blocks intact |
| `--junction_test` | true | |
| `--haplotag` | true | |
| `--hap1 / --hap2` | – | haplotype-resolved assembly: assembly haplotagging + truth benchmark |
| `--asm_min_hapq` | 20 | minimum HipHap HapQ for a read to get an assembly-based `HP` tag |
| `--truth_vcf / --truth_bed` | – | existing truth instead of dipcall |

All parameters with comments: `nextflow.config`. Resources per step: `conf/base.config`.

## Tests

`tests/run_script_tests.sh` runs the python helpers and the report on synthetic data (known haplotypes,
short read blocks, a population phase with long-range switch errors) and checks that the merge never
breaks a read block. It needs only python with pysam, pandas and matplotlib. A full test run on real data:
`-profile vsc_mindwell,test` (chr21–22, all four combinations, so every tool is exercised).

## Citations

Tools used by the pipeline: [CITATIONS.md](CITATIONS.md). Changes: [CHANGELOG.md](CHANGELOG.md).
