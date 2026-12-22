#!/usr/bin/env bash
# Runs the helper scripts (bin/) on synthetic data: no containers, no cluster.
# Needs python3 with pysam, numpy, pandas, matplotlib.
set -euo pipefail
cd "$(dirname "$0")/.."
B=$PWD/bin
T=$PWD/tests/out
rm -rf "$T"
python3 tests/make_synthetic.py "$T"
cd "$T"
idx() { python3 -c "import pysam,sys; pysam.tabix_index(sys.argv[1], preset='vcf', force=True)" "$1"; }

python3 $B/hybrid_merge.py --reads reads.vcf.gz --pop pop.vcf.gz --out final.vcf.gz --blocks data/orientation_whatshap_shapeit4.tsv
idx final.vcf.gz
python3 $B/junction_test.py split reads.vcf.gz split.vcf.gz --min-snps 10
python3 $B/hybrid_merge.py --reads split.vcf.gz --pop pop.vcf.gz --out rejoined.vcf.gz --blocks /dev/null
python3 $B/junction_test.py score split.vcf.gz.splits.tsv reads.vcf.gz rejoined.vcf.gz data/junctions_whatshap_shapeit4.tsv
python3 $B/phase_stats.py reads.vcf.gz data/whatshap_reads.phase_stats.tsv data/whatshap_reads.blocklist.tsv
python3 $B/phase_stats.py final.vcf.gz data/whatshap_shapeit4.phase_stats.tsv data/whatshap_shapeit4.blocklist.tsv

# sanity checks: inside read blocks the merge never changes the relative phase
python3 - <<'PY'
import pysam
r = {(x.chrom, x.pos): (x.samples[0]["GT"], x.samples[0].get("PS")) for x in pysam.VariantFile("reads.vcf.gz") if x.samples[0].phased}
f = {(x.chrom, x.pos): x.samples[0]["GT"] for x in pysam.VariantFile("final.vcf.gz")}
from collections import defaultdict
rel = defaultdict(set)
for k, (gt, ps) in r.items():
    rel[(k[0], ps)].add(gt[0] == f[k][0])
bad = sum(len(v) > 1 for v in rel.values())
assert bad == 0, f"{bad} read blocks were broken by the merge"
print(f"OK: {len(rel)} read blocks kept intact")
PY

python3 - <<'PY'
import json
json.dump(dict(sample="SYNTHETIC", variant_calls="synthetic", chroms=["chr21", "chr22"], combos=["whatshap_shapeit4"],
               hybrid_merge="orient", haplotag_combo="whatshap_shapeit4", haplotag_tool="whatshap",
               run_name="test", started="-", haplotag_bin_mb=1, asm_min_hapq=20), open("data/run_info.json", "w"))
PY
# truth benchmark (mocked whatshap compare against the known haplotypes)
python3 ../mock_whatshap_compare.py truth.vcf.gz final.vcf.gz whatshap_shapeit4 data/whatshap_shapeit4.truth.tsv data/whatshap_shapeit4.truth_switches.bed
python3 ../mock_whatshap_compare.py truth.vcf.gz reads.vcf.gz whatshap_reads data/whatshap_reads.truth.tsv data/whatshap_reads.truth_switches.bed
# assembly-based haplotagging on simulated alignments
python3 ../make_synthetic_asm.py asm
python3 $B/assembly_haplotag.py table asm/hiphap_merged.bam asm/assign.tsv.gz data/asm --min-hapq 20
python3 $B/assembly_haplotag.py tag asm/assign.tsv.gz asm/vcf_tagged.bam asm/tagged.bam data/asm --min-hapq 20
python3 - <<'PY'
import pysam
n = ok = 0
for r in pysam.AlignmentFile("asm/tagged.bam"):
    if r.has_tag("HP"):
        n += 1
        ok += r.get_tag("HP") == int(r.get_tag("ha")[1]) and r.get_tag("hq") >= 20
assert n and ok == n, "HP tag does not match the assigned contig / HapQ filter"
print(f"OK: {n} reads tagged from the assembly")
PY
printf "reads\tn\nall_primary\t1000000\nduplicate_flagged\t42000\n" > data/SYNTHETIC.duplicates.tsv
python3 $B/phasing_report.py --data data --fai ref.fa.fai --out report
echo "Report: $T/report/phasing_report.html"

# LongPhase-TO -> per-chromosome read blocks on the shared het SNP set (mock LongPhase-TO VCF from reads.vcf.gz:
# its phased hets, plus an LOH site and a somatic call; the het SNP set is reads.vcf.gz without phase)
python3 - <<'PY'
import gzip
lines = gzip.open("reads.vcf.gz", "rt").read().splitlines()
hdr = [l for l in lines if l.startswith("#")]
recs = [l.split("\t") for l in lines if not l.startswith("#")]
with open("lpto.vcf", "w") as o, open("het.vcf", "w") as h:
    o.write("\n".join(hdr[:-1] + ["##tumor_purity=0.62", hdr[-1]]) + "\n")
    h.write("\n".join(hdr) + "\n")
    for i, f in enumerate(recs):
        k, v = f[8].split(":"), f[9].split(":")
        gt = v[k.index("GT")]
        g = f.copy()
        if i == 5:                      # LOH: not phased as a het by LongPhase-TO
            g[9] = ":".join(".|1" if x == "GT" else val for x, val in zip(k, v))
        o.write("\t".join(g) + "\n")
        u = f.copy()
        u[9] = ":".join(("0/1" if x == "GT" else ("." if x == "PS" else val)) for x, val in zip(k, v))
        h.write("\t".join(u) + "\n")
    s = recs[0].copy(); s[1] = str(int(s[1]) + 1); s[6] = "PASS"; s[9] = s[9].replace(s[9].split(":")[0], "0|0", 1)
    o.write("\t".join(s) + "\n")
PY
python3 -c "import pysam; pysam.tabix_index('het.vcf', preset='vcf', force=True)"
printf "chr21\t20000000\t30000000\nchr22\t1000000\t5000000\n" > lpto_LOH.bed
mkdir -p purple && printf "purity\tnormFactor\tscore\tdiploidProportion\tploidy\n0.6\t1\t0\t0.5\t3.1\n" > purple/T.purple.purity.tsv
python3 $B/longphase_to_blocks.py --phased lpto.vcf --snps het.vcf.gz --chroms chr21,chr22 --outdir lpto_blocks \
    --summary longphase_to_summary.tsv --loh-bed lpto_LOH.bed --purple-dir purple
python3 - <<'PY'
import pysam
n_in = sum(1 for _ in pysam.VariantFile("het.vcf.gz"))
want = sum(1 for i, x in enumerate(pysam.VariantFile("reads.vcf.gz")) if x.samples[0].phased and i != 5)
got = n = 0
for c in ("chr21", "chr22"):
    for x in pysam.VariantFile(f"lpto_blocks/reads_longphase_to_{c}.vcf.gz"):
        n += 1
        got += x.samples[0].phased
assert n == n_in, f"{n} of {n_in} SNPs written"
assert got == want, f"{got} phased, expected {want}"
s = dict(l.rstrip("\n").split("\t") for l in open("longphase_to_summary.tsv"))
assert s["tumor_purity"] == "0.62" and s["purple_ploidy"] == "3.1" and s["loh_segments"] == "2" and s["somatic_pass"] == "1", s
print(f"OK: LongPhase-TO blocks ({got:,} of {n:,} SNPs phased), summary {s}")
PY

# the same report in tumor-only mode (ClairS-TO funnel) and tumor+normal mode (two duplicate tables)
for mode in tumor_only tumor_normal; do
  rm -rf data_$mode && cp -r data data_$mode
  python3 - data_$mode $mode <<'PY'
import json, sys
d, mode = sys.argv[1], sys.argv[2]
info = json.load(open(f"{d}/run_info.json"))
info.update(mode=mode, normal_sample="SYNTHETIC_normal")
json.dump(info, open(f"{d}/run_info.json", "w"))
if mode == "tumor_only":
    import shutil
    shutil.copy("longphase_to_summary.tsv", d); shutil.copy("lpto_LOH.bed", f"{d}/longphase_to_LOH.bed")
    open(f"{d}/het_funnel.tsv", "w").write(
        "step\tn\nall_records\t900000\ngermline_labelled\t700000\nnonsomatic\t650000\nverdict_germline\t50000\n"
        "germline_biallelic_snps\t600000\nhet_kept\t400000\nsomatic_pass\t3000\n")
else:
    open(f"{d}/SYNTHETIC_normal.duplicates.tsv", "w").write("reads\tn\nall_primary\t900000\nduplicate_flagged\t9000\n")
    open(f"{d}/somatic_haplotag_counts.tsv", "w").write("hp\treads\n0\t500\n1\t2000\n2\t1900\n1-1\t40\n2-1\t35\n3\t5\n")
    open(f"{d}/SYNTHETIC.somatic_haplotagged_purity.out", "w").write("#==========Estimation result===========\nTumor purity: 0.71\n")
PY
  python3 $B/phasing_report.py --data data_$mode --fai ref.fa.fai --out report_$mode --min-vaf 0.05 --max-vaf 0.95
  python3 - report_$mode/phasing_report.html $mode <<'PY'
import sys
h, mode = open(sys.argv[1]).read(), sys.argv[2]
want = (["ClairS-TO", "Verdict_Germline", "tumor BAM", "LongPhase-TO", "0.62", "LOH (LongPhase-TO)", "Loss of heterozygosity"] if mode == "tumor_only"
        else ["SYNTHETIC_normal", "tumor BAM", "LongPhase-S", "0.71", "H2-1 (somatic on H2)"])
missing = [w for w in want if w not in h]
assert not missing, f"{mode} report lacks {missing}"
print(f"OK: {mode} report")
PY
done

# soft read blocks (--block-error, like SHAPEIT4 --use-PS): planted read switch errors should be repaired
cd "$T"
python3 $B/hybrid_merge.py --reads reads.vcf.gz --pop pop.vcf.gz --out soft.vcf.gz --blocks soft_blocks.tsv --block-error 0.001
python3 -c "import pysam; pysam.tabix_index('soft.vcf.gz', preset='vcf', force=True)"
python3 ../mock_whatshap_compare.py truth.vcf.gz final.vcf.gz hard hard.truth.tsv hard.bed
python3 ../mock_whatshap_compare.py truth.vcf.gz soft.vcf.gz soft soft.truth.tsv soft.bed
python3 - <<'PY'
import pandas as pd
h, s = pd.read_csv("hard.truth.tsv", sep="\t"), pd.read_csv("soft.truth.tsv", sep="\t")
sh, ss = h.all_switches.sum(), s.all_switches.sum()
print(f"switches vs truth: intact read blocks {sh}, soft read blocks {ss}")
assert ss < sh, "soft read blocks did not reduce switch errors"
print("OK: soft read blocks reduce switch errors")
PY
