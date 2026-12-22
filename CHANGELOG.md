# Changelog

## Unreleased

- three variant calling modes: normal (Clair3, as before), tumor-only (`--sample_type tumor`: ClairS-TO, germline
  SNPs = `FILTER=NonSomatic` and/or `INFO/Verdict_Germline`, wide VAF window) and tumor + normal (`--normal_bam`:
  Clair3 + het filter + phasing on the normal, haplotagging and single-cell counts on the tumor, ClairS somatic calls
  with the normal's Clair3 VCF)
- duplicate filter runs per BAM; the report shows the duplicate rate of each and states the mode
- LongPhase-TO as the tumor-only read phaser: LOH-aware phasing of the raw ClairS-TO
  calls, read blocks on the shared germline het SNP set (`bin/longphase_to_blocks.py`), LOH segments and PURPLE
  purity / ploidy in the report
- LongPhase-S as the tumor + normal read phaser (`longphase-s phase` on the normal reads), and its somatic haplotagging of the tumor BAM in tumor + normal mode (`--somatic_haplotag`): HP:Z germline /
  somatic sub-haplotype tags, purity, recalibrated somatic VCF
- ClairS-TO / ClairS default models are now the `_ssrs` ones (LongPhase-TO needs `_ss` / `_ssrs`)
- container 1.3.0: LongPhase-TO 1.2.0 and LongPhase-S
- `--read_phaser` defaults to the mode's phaser (normal: whatshap; tumor-only: longphase_to; tumor + normal:
  longphase_s); WhatsHap / LongPhase are for normal mode only
- report: read phaser names may contain `_` (`longphase_to_shapeit4`)
- tube map: the three modes as parallel lanes (calling, het filter, read phasing) that join before population phasing

## v0.1.0

First release.

- Clair3 variant calling in front (or `--vcf` to reuse calls)
- removal of duplicate-flagged (0x400) reads before calling and phasing
- read phasing with WhatsHap or LongPhase; population phasing with SHAPEIT4 or Beagle
- block-orientation hybrid merge (`bin/hybrid_merge.py`) with read blocks as soft constraints (`--read_block_error`,
  like SHAPEIT4 `--use-PS`), next to the WhatsHap re-phasing step
- Beagle as population phaser (under development)
- truth-free QC: junction masking test, read-block vs population agreement, haplotype read fractions
- haplotagging with WhatsHap or LongPhase
- optional haplotagging with a haplotype-resolved assembly via HipHap (`--hap1/--hap2`; under development), with
  read-length, HapQ, per-cell and VCF-agreement reports
- optional benchmark against a haplotype-resolved diploid assembly (dipcall + WhatsHap compare)
- optional cellsnp-lite + ASCAT.sc tables (`--barcodes`)
- self-contained HTML report and tube map (`assets/make_tube_map.py`)
