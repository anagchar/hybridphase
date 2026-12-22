#!/usr/bin/env python3
"""
LongPhase-TO phased VCF -> per-chromosome read-block VCFs for the hybrid merge, plus a summary for the report.

LongPhase-TO phases the whole ClairS-TO call set (germline and somatic, with LOH). The rest of the pipeline works
on the germline het SNPs of FILTER_TUMOR_GERMLINE, so every read phaser sees the same SNP set: each of those SNPs
gets LongPhase-TO's phase where LongPhase-TO phased it as a germline het (GT 0|1 or 1|0 with a PS), and stays an
unphased 0/1 otherwise. One VCF per chromosome is written (header only when a chromosome has no SNPs).

GT encoding of LongPhase-TO (docs/phase.md): germline het 0|1 / 1|0; germline homozygous or LOH .|1 / 1|.;
somatic 0|0 (or .|0 / 0|. in LOH) with the somatic haplotype in GT2 / GT3.
"""
import argparse
import csv
import glob
import gzip
import os

import pysam


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_longphase_to(path):
    """(chrom, pos, ref, alt) -> (gt, ps) for phased germline hets; counts; tumor purity from the header"""
    phased, n = {}, dict(records=0, somatic_pass=0, germline_phased_het=0, germline_loh_or_hom=0, unphased=0)
    purity = None
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##tumor_purity="):
                purity = line.strip().split("=", 1)[1]
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            n["records"] += 1
            if f[6] == "PASS":
                n["somatic_pass"] += 1
            keys = f[8].split(":")
            vals = f[9].split(":")
            fmt = dict(zip(keys, vals))
            gt, ps = fmt.get("GT", "."), fmt.get("PS", ".")
            if gt in ("0|1", "1|0") and ps not in ("", "."):
                phased[(f[0], int(f[1]), f[3], f[4])] = (gt, ps)
                n["germline_phased_het"] += 1
            elif gt in (".|1", "1|."):
                n["germline_loh_or_hom"] += 1
            elif "|" not in gt:
                n["unphased"] += 1
    return phased, n, purity


def purple_ploidy(purple_dir):
    """ploidy from PURPLE's <sample>.purple.purity.tsv, if LongPhase-TO wrote one"""
    for f in sorted(glob.glob(os.path.join(purple_dir or "", "*.purple.purity.tsv"))):
        with open(f) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if rows:
            return rows[0].get("ploidy"), rows[0].get("purity")
    return None, None


def loh_stats(bed):
    segs, bp = 0, 0
    if bed and os.path.exists(bed):
        with open(bed) as fh:
            for line in fh:
                f = line.split("\t")
                if line.startswith(("#", "track", "browser")) or len(f) < 3:
                    continue
                try:
                    bp += int(f[2]) - int(f[1])
                    segs += 1
                except ValueError:
                    continue
    return segs, bp


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--phased", required=True, help="LongPhase-TO <prefix>.vcf")
    a.add_argument("--snps", required=True, help="germline het SNPs (germline_het_snps.vcf.gz)")
    a.add_argument("--chroms", required=True, help="comma-separated chromosomes to write")
    a.add_argument("--outdir", required=True)
    a.add_argument("--prefix", default="reads_longphase_to_")
    a.add_argument("--summary", required=True)
    a.add_argument("--loh-bed")
    a.add_argument("--purple-dir")
    args = a.parse_args()

    chroms = [c for c in args.chroms.split(",") if c]
    phased, n, purity = read_longphase_to(args.phased)
    os.makedirs(args.outdir, exist_ok=True)

    header = []
    with opener(args.snps) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            header.append(line)
    if not any(h.startswith("##FORMAT=<ID=PS,") for h in header):
        header.insert(len(header) - 1, '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set identifier">\n')
    header.insert(len(header) - 1, "##source=longphase_to_blocks.py (LongPhase-TO phase of the germline het SNPs)\n")

    out = {c: open(os.path.join(args.outdir, f"{args.prefix}{c}.vcf"), "w") for c in chroms}
    for fh in out.values():
        fh.writelines(header)
    snps_in = snps_phased = 0
    with opener(args.snps) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in out:
                continue
            snps_in += 1
            keys, vals = f[8].split(":"), f[9].split(":")
            if "PS" not in keys:
                keys.append("PS")
                vals.append(".")
            vals += ["."] * (len(keys) - len(vals))
            hit = phased.get((f[0], int(f[1]), f[3], f[4]))
            vals[keys.index("GT")] = hit[0] if hit else "0/1"
            vals[keys.index("PS")] = hit[1] if hit else "."
            snps_phased += bool(hit)
            f[8], f[9] = ":".join(keys), ":".join(vals)
            out[f[0]].write("\t".join(f) + "\n")
    for c, fh in out.items():
        fh.close()
        pysam.tabix_index(os.path.join(args.outdir, f"{args.prefix}{c}.vcf"), preset="vcf", force=True)

    ploidy, purple_purity = purple_ploidy(args.purple_dir)
    segs, bp = loh_stats(args.loh_bed)
    with open(args.summary, "w") as fh:
        fh.write("key\tvalue\n")
        for k, v in [("tumor_purity", purity), ("purple_purity", purple_purity), ("purple_ploidy", ploidy),
                     ("loh_segments", segs), ("loh_bp", bp), ("records", n["records"]),
                     ("somatic_pass", n["somatic_pass"]), ("germline_phased_het", n["germline_phased_het"]),
                     ("germline_loh_or_hom", n["germline_loh_or_hom"]), ("snps_in", snps_in),
                     ("snps_phased", snps_phased)]:
            fh.write(f"{k}\t{'' if v is None else v}\n")
    print(f"germline het SNPs: {snps_in:,} | phased by LongPhase-TO: {snps_phased:,} | "
          f"LOH segments: {segs} ({bp / 1e6:.1f} Mb) | tumor purity: {purity}")


if __name__ == "__main__":
    main()
