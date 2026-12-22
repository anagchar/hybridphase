#!/usr/bin/env python3
"""
Truth-free phasing report: figures (PNG), tables (TSV) and one self-contained HTML page.

Reads everything the pipeline drops into --data:
  run_info.json                       run parameters
  het_funnel.tsv, het_calls.tsv.gz, het_kept.tsv.gz      variant calling / het SNP filter (Clair3 or ClairS-TO)
  <id>.duplicates.tsv                 duplicate-flagged reads per BAM (tumor and normal in tumor+normal mode)
  <id>.phase_stats.tsv, <id>.blocklist.tsv               per phased VCF (id = <read>_<pop> or <read>_reads)
  orientation_<combo>.tsv             read block vs population phase (hybrid_merge.py)
  junctions_<combo>.tsv               masking test (junction_test.py)
  <combo>.reads_vs_final.tsv/.bed     whatshap compare reads-only vs final
  haplotag_counts.tsv                 reads per chromosome / bin / haplotype
  single_cell_allele_qc.tsv           optional, cellsnp-lite per-cell QC
  longphase_to_summary.tsv, longphase_to_LOH.bed            optional, LongPhase-TO (tumor-only)
  somatic_haplotag_counts.tsv, *_purity.out                optional, LongPhase-S (tumor + normal)

Every section is skipped when its input is missing.
"""
import argparse
import base64
import glob
import html
import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

# ---- palette (dataviz reference palette, light mode) -------------------------------------------
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#9a9993"
INK, INK2, MUTED, GRID, SURFACE, TRACK = "#0b0b0b", "#52514e", "#8a8984", "#e4e3de", "#ffffff", "#efeeea"
SEQ = {"hi": "#184f95", "mid": "#5598e7", "lo": "#b7d3f6"}       # sequential blue, concordance bins
NOTJOINED = "#c9c8c1"
H1, H2, UNTAGGED = SERIES[0], SERIES[1], "#c9c8c1"

plt.rcParams.update({
    "font.family": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 9,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "axes.titlecolor": INK, "axes.titlesize": 10.5,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.major.size": 0, "ytick.major.size": 0, "legend.frameon": False, "legend.fontsize": 8.5,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
})


def ap():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", required=True)
    p.add_argument("--fai", required=True)
    p.add_argument("--out", default=".")
    p.add_argument("--min-qual", type=float, default=20)
    p.add_argument("--min-dp", type=float, default=15)
    p.add_argument("--min-vaf", type=float, default=0.25)
    p.add_argument("--max-vaf", type=float, default=0.75)
    return p.parse_args()


# ---- helpers -------------------------------------------------------------------------------------
def read_tsv(path, **kw):
    try:
        return pd.read_csv(path, sep="\t", **kw) if path and os.path.exists(path) and os.path.getsize(path) else None
    except pd.errors.EmptyDataError:
        return None


def by_suffix(data, suffix, prefix=""):
    out = {}
    for f in sorted(glob.glob(os.path.join(data, f"{prefix}*{suffix}"))):
        out[os.path.basename(f)[len(prefix):-len(suffix)]] = f
    return out


def n50(x):
    x = np.sort(np.asarray(x, dtype=float))[::-1]
    if not len(x):
        return 0.0
    return float(x[np.searchsorted(np.cumsum(x), x.sum() / 2)])


def fmt_bp(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "–"
    x = float(x)
    if x >= 1e6:
        return f"{x / 1e6:.2f} Mb"
    if x >= 1e3:
        return f"{x / 1e3:.1f} kb"
    return f"{x:.0f} bp"


def pretty(id_):
    """whatshap_shapeit4 -> WhatsHap + SHAPEIT4 ; whatshap_reads -> WhatsHap (reads only)"""
    names = {"whatshap": "WhatsHap", "longphase": "LongPhase", "longphase_to": "LongPhase-TO", "longphase_s": "LongPhase-S",
             "shapeit4": "SHAPEIT4", "beagle": "Beagle"}
    r, p = id_.rsplit("_", 1)        # the read phaser may contain "_" (longphase_to, longphase_s)
    if p in ("reads", "none"):
        return f"{names.get(r, r)} (reads only)"
    return f"{names.get(r, r)} + {names.get(p, p)}"


class Report:
    def __init__(self, out):
        self.out = out
        self.sections = []
        os.makedirs(os.path.join(out, "figures"), exist_ok=True)
        os.makedirs(os.path.join(out, "tables"), exist_ok=True)

    def fig(self, fig, name):
        path = os.path.join(self.out, "figures", f"{name}.png")
        fig.savefig(path, dpi=170, bbox_inches="tight")
        plt.close(fig)
        return path

    def table(self, df, name):
        df.to_csv(os.path.join(self.out, "tables", f"{name}.tsv"), sep="\t", index=False)

    def add(self, title, intro, items):
        self.sections.append((title, intro, items))


def legend_below(ax, handles=None, ncol=4, y=-0.14, **kw):
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, y), ncol=ncol, **kw)


def kfmt(v, _=None):
    return f"{v / 1e3:g}k" if abs(v) >= 1e3 else f"{v:g}"


# ---- sections ------------------------------------------------------------------------------------
def section_variants(R, d, a, chroms, lens, kpi, info=None):
    funnel = read_tsv(os.path.join(d, "het_funnel.tsv"))
    calls = read_tsv(os.path.join(d, "het_calls.tsv.gz"))
    kept = read_tsv(os.path.join(d, "het_kept.tsv.gz"))
    if funnel is None and calls is None:
        return
    info = info or {}
    mode = info.get("mode", "normal")
    tumor_only = mode == "tumor_only" or (funnel is not None and "germline_labelled" in set(funnel.step))
    items = []
    # one file per BAM: the sample and, in tumor+normal mode, the normal
    for f_dup in sorted(glob.glob(os.path.join(d, "*.duplicates.tsv"))):
        dd = read_tsv(f_dup).set_index("reads")["n"]
        name = os.path.basename(f_dup)[: -len(".duplicates.tsv")]
        if dd.get("all_primary", 0):
            kpi.append((f"Duplicate-flagged reads removed · {name}",
                        f"{100 * dd['duplicate_flagged'] / dd['all_primary']:.1f}%",
                        f"{int(dd['duplicate_flagged']):,} of {int(dd['all_primary']):,} primary reads"))
    if funnel is not None:
        f = funnel.set_index("step")["n"]
        if tumor_only:
            kpi.append(("Germline het SNPs kept", f"{int(f.get('het_kept', 0)):,}",
                        f"of {int(f.get('germline_biallelic_snps', 0)):,} germline-labelled SNPs (ClairS-TO)"))
            kpi.append(("Somatic PASS calls (ClairS-TO)", f"{int(f.get('somatic_pass', 0)):,}",
                        f"germline labels: {int(f.get('nonsomatic', 0)):,} NonSomatic (panels of normals), "
                        f"{int(f.get('verdict_germline', 0)):,} Verdict_Germline"))
            labels = {"all_records": "All ClairS-TO records", "germline_labelled": "NonSomatic or Verdict_Germline",
                      "germline_biallelic_snps": "Germline biallelic SNPs", "het_kept": "After DP/VAF filter"}
        else:
            kpi.append(("Germline het SNPs kept", f"{int(f.get('het_kept', 0)):,}",
                        f"of {int(f.get('het', 0)):,} PASS het SNPs"))
            labels = {"all_records": "All Clair3 records", "pass": "PASS", "pass_biallelic_snps": "PASS biallelic SNPs",
                      "het": "Heterozygous", "het_kept": "Het after QUAL/DP/VAF filter"}
        fu = f.reindex([k for k in labels if k in f.index])
        fig, ax = plt.subplots(figsize=(7.2, 2.4))
        y = np.arange(len(fu))[::-1]
        ax.barh(y, fu.values, color=SERIES[0], height=0.55)
        for yy, v in zip(y, fu.values):
            ax.text(v, yy, f"  {int(v):,}", va="center", ha="left", color=INK, fontsize=8.5)
        ax.set_yticks(y, [labels[k] for k in fu.index])
        ax.set_xlim(0, fu.max() * 1.22)
        ax.grid(axis="y", visible=False)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e6:.1f}M" if v >= 1e6 else f"{v:,.0f}"))
        ax.set_title("From variant calls to the SNPs used for phasing")
        items.append(("fig", R.fig(fig, "01_het_funnel"), "Counts at each step of the germline het SNP filter."))
        R.table(funnel, "01_het_funnel")

    if calls is not None and len(calls):
        calls["vaf"] = calls.ad_alt / (calls.ad_ref + calls.ad_alt).replace(0, np.nan)
        if kept is not None:
            k = set(zip(kept.chrom, kept.pos))
            calls["kept"] = [(c, p) in k for c, p in zip(calls.chrom, calls.pos)]
        else:
            calls["kept"] = ((calls.qual >= a.min_qual) & (calls.dp >= a.min_dp)
                             & calls.vaf.between(a.min_vaf, a.max_vaf))
        fig, axes = plt.subplots(1, 3, figsize=(11, 2.9))
        specs = [("vaf", "VAF (alt / (ref + alt))", np.linspace(0, 1, 51), [a.min_vaf, a.max_vaf]),
                 ("dp", "Depth (DP)", np.arange(0, np.nanpercentile(calls.dp, 99.5) + 2, 1), [a.min_dp]),
                 ("qual", "QUAL", np.linspace(0, np.nanpercentile(calls.qual, 99.5), 60), [a.min_qual])]
        for ax, (col, lab, bins, thr) in zip(axes, specs):
            ax.hist(calls[col].dropna(), bins=bins, color=SERIES[0], alpha=0.25,
                    label="all germline-labelled SNPs" if tumor_only else "all PASS het SNPs")
            ax.hist(calls.loc[calls.kept, col].dropna(), bins=bins, histtype="step", color=SERIES[0], lw=1.6,
                    label="kept")
            for t in thr:
                ax.axvline(t, color=INK2, lw=1, ls=(0, (3, 2)))
            ax.set_xlabel(lab)
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(kfmt))
        axes[0].set_ylabel("het SNPs")
        axes[0].set_title("Filter thresholds (dashed)")
        legend_below(axes[0], ncol=2)
        fig.tight_layout()
        items.append(("fig", R.fig(fig, "02_het_filter_distributions"),
                      ("VAF, depth and QUAL of all germline-labelled ClairS-TO SNPs; the outline shows the SNPs "
                       "that pass. In a tumor, copy-number changes spread germline hets away from 0.5 (hence the "
                       "wide VAF window); homozygous SNPs and complete LOH sit near 1. ClairS-TO QUAL is a somatic "
                       "score and is not filtered on." if tumor_only else
                       "VAF, depth and QUAL of all PASS heterozygous SNPs; the outline shows the SNPs that pass. "
                       "A germline sample should give one VAF peak at 0.5.")))

        kc = calls[calls.kept].groupby("chrom").size().reindex(chroms).fillna(0)
        dens = kc / (lens.reindex(chroms) / 1e6)
        fig, ax = plt.subplots(figsize=(11, 2.6))
        x = np.arange(len(chroms))
        ax.bar(x, dens.values, color=SERIES[0], width=0.62)
        ax.axhline(np.nanmedian(dens.values), color=INK2, lw=1, ls=(0, (3, 2)))
        ax.text(len(chroms) - 0.4, np.nanmedian(dens.values), " median", va="bottom", ha="right", color=INK2, fontsize=8)
        ax.set_xticks(x, [c.replace("chr", "") for c in chroms])
        ax.grid(axis="x", visible=False)
        ax.set_ylabel("het SNPs per Mb")
        ax.set_title("Het SNP density per chromosome")
        items.append(("fig", R.fig(fig, "03_het_density"),
                      "Kept het SNPs per Mb of chromosome. Low values flag LOH or poorly covered chromosomes."))
        R.table(pd.DataFrame({"chrom": chroms, "het_snps_kept": kc.values.astype(int),
                              "per_mb": dens.values.round(2)}), "03_het_density")
    if tumor_only:
        intro = ("Tumor-only: ClairS-TO calls on the tumor. Germline SNPs are the calls ClairS-TO labels as "
                 "germline (FILTER NonSomatic: in a panel of normals; INFO Verdict_Germline: fits germline under its "
                 "purity / copy-number model), biallelic, with the depth and VAF thresholds of the run.")
        if funnel is not None and int(funnel.set_index("step")["n"].get("verdict_germline", 0)) == 0:
            intro += (" No call carries Verdict_Germline: Verdict probably did not run (missing CNA resources "
                      "or alleleCounter in the container; see run_clairs_to.log), so only panel-of-normals "
                      "sites were used.")
    elif mode == "tumor_normal":
        intro = (f"Tumor + normal: Clair3 calls on the normal ({info.get('normal_sample', 'normal')}), filtered to "
                 "biallelic PASS heterozygous SNPs with the QUAL, depth and VAF thresholds of the run. These SNPs "
                 "are phased with the normal reads; the tumor BAM is haplotagged with the result.")
    else:
        intro = "Clair3 calls, filtered to biallelic PASS heterozygous SNPs with the QUAL, depth and VAF thresholds of the run."
    R.add("1 · Variant calling and het SNP selection", intro, items)


def read_kv(path):
    t = read_tsv(path)
    return {} if t is None else {str(k): v for k, v in zip(t.key, t.value)}


def section_tumor_phasing(R, d, chroms, lens, kpi):
    """LongPhase-TO (tumor-only) and LongPhase-S (tumor + normal): purity, ploidy, LOH, somatic haplotags"""
    items = []
    s = read_kv(os.path.join(d, "longphase_to_summary.tsv"))
    if s:
        def num(k):
            v = s.get(k)
            try:
                return float(v)
            except (TypeError, ValueError):
                return None
        tp, pl = num("tumor_purity"), num("purple_ploidy")
        if tp is not None:
            kpi.append(("Tumor DNA fraction (LongPhase-TO)", f"{tp:.2f}",
                        f"ploidy {pl:.2f} (PURPLE)" if pl is not None else "PURPLE ploidy not available"))
        if num("loh_bp") is not None:
            kpi.append(("LOH (LongPhase-TO)", f"{num('loh_bp') / 1e6:,.0f} Mb", f"{int(num('loh_segments') or 0)} segments"))
        rows = [("ClairS-TO records phased by LongPhase-TO", s.get("records")),
                ("somatic (FILTER PASS after recalibration)", s.get("somatic_pass")),
                ("germline hets phased (GT 0|1 / 1|0)", s.get("germline_phased_het")),
                ("germline homozygous or in LOH (GT .|1 / 1|.)", s.get("germline_loh_or_hom")),
                ("germline het SNPs of the run (shared set)", s.get("snps_in")),
                ("... of which phased by LongPhase-TO", s.get("snps_phased"))]
        t = pd.DataFrame(rows, columns=["what", "n"])
        R.table(t, "11_longphase_to_summary")
        items.append(("table", t, "LongPhase-TO call classes; the read blocks use the germline het SNPs of the run."))
        loh_f = os.path.join(d, "longphase_to_LOH.bed")
        if os.path.exists(loh_f) and os.path.getsize(loh_f):
            loh = pd.read_csv(loh_f, sep="\t", header=None, comment="#", usecols=[0, 1, 2], names=["chrom", "start", "end"])
            loh = loh[loh.chrom.isin(chroms)]
            if len(loh):
                fig, ax = plt.subplots(figsize=(11, 0.28 * len(chroms) + 0.9))
                y = {c: i for i, c in enumerate(chroms)}
                L = lens.reindex(chroms).fillna(0)
                for c in chroms:
                    ax.barh(y[c], L[c] / 1e6, color="#e9e8e4", height=0.6)
                for _, r in loh.iterrows():
                    ax.barh(y[r.chrom], (r.end - r.start) / 1e6, left=r.start / 1e6, color=SERIES[0], height=0.6)
                ax.set_yticks(range(len(chroms)), [c.replace("chr", "") for c in chroms])
                ax.invert_yaxis()
                ax.set_xlabel("Mb")
                ax.grid(axis="y", visible=False)
                ax.set_title("LOH segments (LongPhase-TO)")
                items.append(("fig", R.fig(fig, "11_longphase_to_loh"),
                              "Loss of heterozygosity found by LongPhase-TO from the depletion of het sites. Reads at the "
                              "LOH boundaries carry the retained haplotype across each segment."))
                R.table(loh, "11_longphase_to_loh")
    pur = glob.glob(os.path.join(d, "*_purity.out"))
    if pur:
        txt = open(pur[0]).read()
        m = re.search(r"Tumor purity:\s*([0-9.]+)", txt)
        if m:
            kpi.append(("Tumor purity (LongPhase-S)", f"{float(m.group(1)):.2f}", "tumor + normal, somatic haplotagging"))
    cnt = read_tsv(os.path.join(d, "somatic_haplotag_counts.tsv"))
    if cnt is not None and len(cnt):
        cnt["hp"] = cnt.hp.astype(str)
        tot = cnt.reads.sum()
        lab = {"0": "untagged", "1": "H1 (germline)", "2": "H2 (germline)", "1-1": "H1-1 (somatic on H1)",
               "2-1": "H2-1 (somatic on H2)", "3": "H3 (somatic, no germline haplotype)"}
        cnt["tag"] = [lab.get(h, h) for h in cnt.hp]
        cnt["percent"] = (100 * cnt.reads / max(tot, 1)).round(2)
        order = {h: i for i, h in enumerate(lab)}
        cnt = cnt.sort_values("hp", key=lambda x: x.map(lambda h: order.get(h, 99)))
        som = cnt[cnt.hp.isin(["1-1", "2-1", "3"])].reads.sum()
        kpi.append(("Somatic reads (LongPhase-S)", f"{100 * som / max(tot, 1):.2f}%", f"{int(som):,} of {int(tot):,} primary tumor reads"))
        t = cnt[["tag", "hp", "reads", "percent"]]
        R.table(t, "12_somatic_haplotag_counts")
        items.append(("table", t, "Primary reads of the LongPhase-S tagged tumor BAM per HP:Z tag."))
    if items:
        R.add("Tumor phasing (LongPhase-TO / LongPhase-S)",
              "Tumor-aware tools of the LongPhase family: LongPhase-TO (tumor-only) phases germline and somatic alleles "
              "together, finds LOH and fits tumor DNA fraction and ploidy; LongPhase-S (tumor + normal) tags tumor reads "
              "with germline and somatic sub-haplotypes (HP:Z 1, 2, 1-1, 2-1, 3) in 05_haplotag/somatic/.", items)


def section_completeness(R, d, chroms, lens, ids, colors, primary, kpi):
    stats = {i: read_tsv(f) for i, f in by_suffix(d, ".phase_stats.tsv").items()}
    stats = {i: s for i, s in stats.items() if s is not None}
    blocks = {i: read_tsv(f) for i, f in by_suffix(d, ".blocklist.tsv").items()}
    if not stats:
        return
    items = []
    order = [i for i in ids if i in stats]
    rows = []
    for i in order:
        s = stats[i].set_index("chrom")
        al = s.loc["ALL"] if "ALL" in s.index else None
        if al is None:
            continue
        rows.append(dict(method=pretty(i), id=i, het_snvs=int(al.het_snvs), phased=int(al.phased),
                         phased_pct=round(float(al.phased_pct), 2), blocks=int(al.blocks),
                         block_n50=fmt_bp(al.block_n50_bp), largest_block=fmt_bp(al.largest_block_bp)))
    summ = pd.DataFrame(rows)
    R.table(summ, "04_phasing_summary")
    items.append(("table", summ.drop(columns=["id"]), "Genome-wide phasing statistics for each phased VCF."))
    for i in order:
        if i.endswith("_reads"):
            al = stats[i].set_index("chrom").loc["ALL"]
            kpi.append((f"Read-block N50 · {pretty(i).split(' ')[0]}", fmt_bp(al.block_n50_bp),
                        f"{float(al.phased_pct):.1f}% of het SNPs phased by reads"))
    if primary in stats:
        al = stats[primary].set_index("chrom").loc["ALL"]
        kpi.append((f"Phased · {pretty(primary)}", f"{float(al.phased_pct):.1f}%",
                    f"block N50 {fmt_bp(al.block_n50_bp)}"))

    # phased % per chromosome
    fig, ax = plt.subplots(figsize=(11, 3.0))
    x = np.arange(len(chroms))
    for i in order:
        s = stats[i].set_index("chrom").reindex(chroms)
        ls = (0, (3, 2)) if i.endswith("_reads") else "-"
        ax.plot(x, s.phased_pct, color=colors[i], ls=ls, marker="o", ms=4, lw=1.6, label=pretty(i))
    ax.set_xticks(x, [c.replace("chr", "") for c in chroms])
    ax.set_ylabel("% het SNPs phased")
    ax.grid(axis="x", visible=False)
    ax.set_title("Phasing completeness per chromosome")
    legend_below(ax, ncol=3)
    items.append(("fig", R.fig(fig, "05_phased_fraction"),
                  "Dashed = read-only blocks, solid = after the population step. "
                  "Read-only SNPs that fall in no block (singletons) are left unphased."))

    # chromosome-scale N50 per chromosome
    fig, ax = plt.subplots(figsize=(11, 3.0))
    for i in order:
        s = stats[i].set_index("chrom").reindex(chroms)
        ls = (0, (3, 2)) if i.endswith("_reads") else "-"
        ax.plot(x, s.block_n50_bp / 1e6, color=colors[i], ls=ls, marker="o", ms=4, lw=1.6, label=pretty(i))
    ax.plot(x, lens.reindex(chroms) / 1e6, color=MUTED, lw=1, ls=":", label="chromosome length")
    ax.set_yscale("log")
    ax.set_xticks(x, [c.replace("chr", "") for c in chroms])
    ax.set_ylabel("block N50 (Mb, log)")
    ax.grid(axis="x", visible=False)
    ax.set_title("Phase block N50 per chromosome")
    legend_below(ax, ncol=3)
    items.append(("fig", R.fig(fig, "06_block_n50"),
                  "Read blocks are limited by read length and het SNP spacing; the population step should lift "
                  "N50 close to the chromosome length (dotted)."))

    # read-block length distribution
    rb = {i: blocks[i] for i in order if i.endswith("_reads") and blocks.get(i) is not None}
    if rb:
        fig, axes = plt.subplots(1, 2, figsize=(11, 3.0))
        allspan = np.concatenate([b.span_bp.values for b in rb.values()])
        bins = np.logspace(np.log10(max(allspan.min(), 10)), np.log10(allspan.max() + 1), 50)
        for i, b in rb.items():
            b = b[b.n_snvs >= 2]
            axes[0].hist(b.span_bp, bins=bins, histtype="step", lw=1.8, color=colors[i], label=pretty(i))
            nn = n50(b.span_bp)
            axes[0].axvline(nn, color=colors[i], lw=1, ls=(0, (3, 2)))
            srt = b.sort_values("span_bp", ascending=False)
            cum = srt.n_snvs.cumsum() / srt.n_snvs.sum() * 100
            axes[1].plot(srt.span_bp, cum, color=colors[i], label=pretty(i))
        axes[0].set_xscale("log")
        axes[0].set_xlabel("read block span (bp, log)")
        axes[0].set_ylabel("blocks")
        axes[0].set_title("Read block lengths (dashed = N50)")
        axes[1].set_xscale("log")
        axes[1].invert_xaxis()
        axes[1].set_xlabel("block span ≥ x (bp, log)")
        axes[1].set_ylabel("% of phased SNPs")
        axes[1].set_title("Phased SNPs in blocks at least this long")
        legend_below(axes[0], ncol=2)
        fig.tight_layout()
        items.append(("fig", R.fig(fig, "07_read_block_lengths"), "Read-only phase blocks (≥ 2 SNPs)."))

        # gaps between consecutive read blocks = what the population phaser has to bridge
        gaps = []
        for i, b in rb.items():
            b = b[b.n_snvs >= 2].sort_values(["chrom", "start"])
            g = (b.start.shift(-1) - b.end)[b.chrom == b.chrom.shift(-1)]
            gaps.append(pd.DataFrame({"id": i, "gap_bp": g.dropna().values}))
        R.real_gaps = pd.concat(gaps)
    R.add("2 · Phasing completeness and block lengths",
          "How much of the het SNPs each method phases and how long the phase blocks are, for the read-only "
          "blocks and for every read × population combination.", items)
    return blocks


def ideogram(R, d, chroms, lens, combos, colors):
    ori = {c: read_tsv(f) for c, f in by_suffix(d, ".tsv", "orientation_").items()}
    ori = {c: o for c, o in ori.items() if o is not None and c in combos and not c.endswith("_none")}
    if not ori:
        return []
    beds = {}
    for c in ori:
        b = read_tsv(os.path.join(d, f"{c}.reads_vs_final.bed"), header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
        beds[c] = b
    items = []
    n = len(ori)
    xmax = lens.reindex(chroms).max() / 1e6
    fig, axes = plt.subplots(1, n, figsize=(6.0 * n, 0.24 * len(chroms) + 1.6), sharey=True, squeeze=False)
    for ax, (c, o) in zip(axes[0], ori.items()):
        o = o.copy()
        o["conc"] = pd.to_numeric(o.concordance, errors="coerce")
        o["col"] = np.where(o.joined == 1,
                            np.where(o.conc >= 0.9, SEQ["hi"], np.where(o.conc >= 0.7, SEQ["mid"], SEQ["lo"])),
                            NOTJOINED)
        for y, ch in enumerate(chroms):
            ax.barh(y, lens.get(ch, 0) / 1e6, height=0.62, color=TRACK, lw=0)
            sub = o[o.chrom == ch]
            if len(sub):
                ax.barh(np.full(len(sub), y), (sub.span_bp.clip(lower=2e4)) / 1e6, left=sub.start / 1e6,
                        height=0.62, color=sub.col, lw=0)
            b = beds.get(c)
            if b is not None:
                sw = b[b.chrom == ch]
                if len(sw):
                    ax.vlines((sw.s + sw.e) / 2e6, y - 0.5, y - 0.33, color=INK, lw=0.5)
        ax.set_title(pretty(c))
        ax.set_xlim(0, xmax * 1.02)
        ax.set_ylim(len(chroms) - 0.4, -0.9)
        ax.set_xlabel("position (Mb)")
        ax.grid(axis="y", visible=False)
    axes[0][0].set_yticks(range(len(chroms)), [c.replace("chr", "") for c in chroms])
    handles = [Patch(color=SEQ["hi"], label="oriented, ≥ 90% SNPs agree"),
               Patch(color=SEQ["mid"], label="oriented, 70–90%"),
               Patch(color=SEQ["lo"], label="oriented, < 70%"),
               Patch(color=NOTJOINED, label="not oriented (too few panel SNPs / tie)"),
               Patch(color=TRACK, label="no read block")]
    fig.legend(handles=handles, loc="lower left", ncol=5, bbox_to_anchor=(0.01, -0.04), frameon=False)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    items.append(("fig", R.fig(fig, "08_block_orientation_ideogram"),
                  "Each bar is a read block, coloured by how many of its SNPs agree with the population phase in "
                  "the block's best orientation. Black ticks above a chromosome: switches between the read-only "
                  "and the final phasing (should be rare)."))
    return items


def section_orientation(R, d, chroms, lens, combos, colors, kpi):
    items = ideogram(R, d, chroms, lens, combos, colors)
    ori = {c: read_tsv(f) for c, f in by_suffix(d, ".tsv", "orientation_").items()}
    ori = {c: o for c, o in ori.items() if o is not None and c in combos and not c.endswith("_none")}
    if ori:
        bins = [0, 1e3, 5e3, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6, np.inf]
        labs = ["<1k", "1–5k", "5–20k", "20–50k", "50–100k", "100–200k", "200–500k", "0.5–1M", ">1M"]
        fig, axes = plt.subplots(1, 2, figsize=(11, 3.1))
        rows = []
        for c, o in ori.items():
            o = o.copy()
            o["conc"] = pd.to_numeric(o.concordance, errors="coerce")
            o["bin"] = pd.cut(o.span_bp, bins, labels=labs)
            g = o.groupby("bin", observed=False)
            joined = g.joined.mean() * 100
            conc = o[o.joined == 1].groupby("bin", observed=False).conc.median() * 100
            x = np.arange(len(labs))
            axes[0].plot(x, joined.values, color=colors[c], marker="o", ms=4, label=pretty(c))
            axes[1].plot(x, conc.values, color=colors[c], marker="o", ms=4, label=pretty(c))
            snp_w = (o.joined * o.n_snps).sum() / o.n_snps.sum() * 100
            n_split = int(o.loc[o.part > 0, "parent_ps"].nunique()) if "part" in o else 0
            n_blocks = len(o) - int((o.part > 0).sum()) if "part" in o else len(o)
            rows.append(dict(method=pretty(c), read_blocks=n_blocks, split_by_population=n_split,
                             parts_oriented=int(o.joined.sum()),
                             snps_in_oriented_blocks_pct=round(snp_w, 2),
                             median_concordance_pct=round(o.loc[o.joined == 1, "conc"].median() * 100, 2),
                             blocks_below_70pct=int(((o.joined == 1) & (o.conc < 0.7)).sum())))
        for ax in axes:
            ax.set_xticks(np.arange(len(labs)), labs, rotation=30, ha="right")
            ax.set_xlabel("read block span (bp)")
            ax.grid(axis="x", visible=False)
        axes[0].set_ylabel("% of blocks oriented")
        axes[0].set_title("Blocks the population phase can orient")
        axes[1].set_ylabel("median % SNPs agreeing")
        axes[1].set_title("Agreement inside oriented blocks")
        axes[1].set_ylim(48, 101)
        legend_below(axes[0], ncol=2, y=-0.42)
        fig.tight_layout()
        items.append(("fig", R.fig(fig, "09_orientation_vs_block_size"),
                      "Small blocks share few SNPs with the panel and are harder to orient. Inside an oriented "
                      "block, agreement below 100% means read phase and population phase disagree at some SNPs "
                      "(population switch errors, or read phasing errors). With --read_block_error, blocks where a "
                      "long run of SNPs confidently disagrees are split first (split_by_population)."))
        t = pd.DataFrame(rows)
        R.table(t, "09_block_orientation")
        items.append(("table", t, "Read blocks vs population phase."))

    # reads vs final
    cmp_ = {c: read_tsv(f) for c, f in by_suffix(d, ".reads_vs_final.tsv").items()}
    cmp_ = {c: t for c, t in cmp_.items() if t is not None}
    if cmp_:
        fig, ax = plt.subplots(figsize=(11, 2.8))
        x = np.arange(len(chroms))
        w = 0.8 / len(cmp_)
        rows = []
        for k, (c, t) in enumerate(cmp_.items()):
            t = t.set_index("chromosome").reindex(chroms)
            rate = 100 * t.all_switches / t.all_assessed_pairs
            ax.bar(x - 0.4 + w * (k + 0.5), rate.values, width=w * 0.9, color=colors.get(c, OTHER), label=pretty(c))
            rows.append(dict(method=pretty(c), assessed_pairs=int(t.all_assessed_pairs.sum()),
                             switches=int(t.all_switches.sum()),
                             switch_rate_pct=round(100 * t.all_switches.sum() / t.all_assessed_pairs.sum(), 4)))
        ax.set_xticks(x, [c.replace("chr", "") for c in chroms])
        ax.set_ylabel("switch rate (%)")
        ax.grid(axis="x", visible=False)
        ax.set_title("Final phasing vs read blocks (switches inside read blocks)")
        legend_below(ax, ncol=3)
        items.append(("fig", R.fig(fig, "10_reads_vs_final"),
                      "Switches between the read-only blocks and the final VCF, counted inside read blocks. With "
                      "--hybrid_merge orient this is 0 by construction; with whatshap it shows where the population "
                      "pseudo-read overruled the reads."))
        t = pd.DataFrame(rows)
        R.table(t, "10_reads_vs_final")
        items.append(("table", t, ""))
    if items:
        R.add("3 · Read blocks vs population phase",
              "Without a truth set, the read blocks are the best local truth: they are compared with the "
              "population phase that is used to connect them.", items)


def section_junctions(R, d, combos, colors, kpi):
    jt = {c: read_tsv(f) for c, f in by_suffix(d, ".tsv", "junctions_").items()}
    jt = {c: t for c, t in jt.items() if t is not None and len(t)}
    if not jt:
        return
    items = []
    bins = [0, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5, np.inf]
    labs = ["<2k", "2–5k", "5–10k", "10–20k", "20–50k", "50–100k", ">100k"]
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.2))
    x = np.arange(len(labs))
    w = 0.8 / len(jt)
    for k, (c, t) in enumerate(jt.items()):
        res = t[t.status != "not_joined"].copy()
        res["bin"] = pd.cut(res.gap_bp, bins, labels=labs)
        g = res.groupby("bin", observed=False)
        rate = g.status.apply(lambda s: 100 * (s == "wrong").mean() if len(s) else np.nan)
        axes[0].bar(x - 0.4 + w * (k + 0.5), rate.values, width=w * 0.9, color=colors.get(c, OTHER), label=pretty(c))
        nw = int((t.status == "wrong").sum())
        nj = int((t.status != "not_joined").sum())
        rows.append(dict(method=pretty(c), test_junctions=len(t), rejoined=nj,
                         rejoined_pct=round(100 * nj / len(t), 2), wrong=nw,
                         wrong_join_pct=round(100 * nw / nj, 3) if nj else np.nan,
                         median_test_gap=fmt_bp(t.gap_bp.median())))
    axes[0].set_xticks(x, labs, rotation=30, ha="right")
    axes[0].set_xlabel("gap between the two halves (bp)")
    axes[0].set_ylabel("% joined the wrong way")
    axes[0].grid(axis="x", visible=False)
    axes[0].set_title("Masked junctions re-joined wrongly")
    legend_below(axes[0], ncol=2, y=-0.42)

    # test gaps vs real gaps: the test is only representative where they overlap
    tg = pd.concat(jt.values()).gap_bp
    hb = np.logspace(0, 7, 50)
    axes[1].hist(tg, bins=hb, histtype="step", lw=1.8, color=INK2, density=True, label="test junctions")
    if getattr(R, "real_gaps", None) is not None and len(R.real_gaps):
        for i, g in R.real_gaps.groupby("id"):
            axes[1].hist(g.gap_bp.clip(lower=1), bins=hb, histtype="step", lw=1.8, color=colors.get(i, OTHER),
                         density=True, label=f"real gaps · {pretty(i)}")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("gap (bp, log)")
    axes[1].set_ylabel("density")
    axes[1].set_title("Gaps: test junctions vs real block junctions")
    legend_below(axes[1], ncol=1)
    fig.tight_layout()
    items.append(("fig", R.fig(fig, "11_junction_test"),
                  "Every read block with enough SNPs is split in the middle and the population phaser re-joins the "
                  "halves blind; the reads say which way is right. Real junctions span larger gaps than these test "
                  "junctions (right), so read the error rate per gap bin, not only the overall rate."))
    t = pd.DataFrame(rows)
    R.table(t, "11_junction_test")
    items.append(("table", t, ""))
    best = t.sort_values("wrong_join_pct").iloc[0]
    kpi.append(("Wrong joins (masking test)", f"{best.wrong_join_pct:.2f}%", f"best: {best.method}"))
    R.add("4 · Junction test (truth-free benchmark)",
          "How often does the population phaser connect two read blocks the wrong way round? Measured by "
          "hiding links that the reads already know.", items)


def section_haplotag(R, d, chroms, lens, kpi, primary, tool, bin_mb=1, mode="normal"):
    t = read_tsv(os.path.join(d, "haplotag_counts.tsv"))
    if t is None or not len(t):
        return
    t = t[t.chrom.isin(chroms)]
    items = []
    per = t.pivot_table(index="chrom", columns="hp", values="reads", aggfunc="sum").reindex(chroms).fillna(0)
    for h in (0, 1, 2):
        if h not in per:
            per[h] = 0
    tot = per.sum(axis=1)
    pct = per.div(tot.replace(0, np.nan), axis=0) * 100
    tagged = 100 * (per[1].sum() + per[2].sum()) / tot.sum()
    kpi.append(("Reads haplotagged", f"{tagged:.1f}%", f"H1 : H2 = {per[1].sum() / max(per[2].sum(), 1):.3f}"))
    fig, ax = plt.subplots(figsize=(11, 2.9))
    x = np.arange(len(chroms))
    bottom = np.zeros(len(chroms))
    for h, col, lab in [(1, H1, "H1"), (2, H2, "H2"), (0, UNTAGGED, "untagged")]:
        ax.bar(x, pct[h].values, bottom=bottom, color=col, width=0.62, label=lab, edgecolor=SURFACE, lw=1)
        bottom += pct[h].fillna(0).values
    ax.set_xticks(x, [c.replace("chr", "") for c in chroms])
    ax.set_ylabel("% primary reads")
    ax.set_ylim(0, 100)
    ax.grid(axis="x", visible=False)
    ax.set_title(f"Haplotagged reads per chromosome · {pretty(primary)} · {tool}")
    legend_below(ax, ncol=3)
    items.append(("fig", R.fig(fig, "13_haplotag_per_chrom"), "Primary mapped reads assigned to H1, H2 or neither."))
    out = per.rename(columns={0: "untagged", 1: "H1", 2: "H2"}).reset_index()
    R.table(out, "13_haplotag_per_chrom")

    # H1 fraction along the genome
    b = t[t.hp.isin([1, 2])].pivot_table(index=["chrom", "bin"], columns="hp", values="reads", aggfunc="sum").fillna(0)
    b = b[(b[1] + b[2]) >= 20].reset_index()
    if len(b):
        b["frac"] = b[1] / (b[1] + b[2])
        offs, o = {}, 0
        for c in chroms:
            offs[c] = o
            o += lens.get(c, 0)
        binsize = float(bin_mb) * 1e6
        b["gpos"] = [offs[c] + (k + 0.5) * binsize for c, k in zip(b.chrom, b.bin)]
        fig, ax = plt.subplots(figsize=(11, 2.8))
        for k, c in enumerate(chroms):
            if k % 2:
                ax.axvspan(offs[c] / 1e6, (offs[c] + lens.get(c, 0)) / 1e6, color=TRACK, lw=0)
        ax.scatter(b.gpos / 1e6, b.frac, s=3, color=SERIES[0], lw=0)
        ax.axhline(0.5, color=INK2, lw=1, ls=(0, (3, 2)))
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlim(0, o / 1e6)
        ax.set_xticks([(offs[c] + lens.get(c, 0) / 2) / 1e6 for c in chroms], [c.replace("chr", "") for c in chroms])
        ax.grid(False)
        ax.set_ylabel("H1 / (H1 + H2)")
        ax.set_title(f"Haplotype 1 read fraction along the genome ({binsize / 1e6:g} Mb bins)")
        items.append(("fig", R.fig(fig, "14_haplotype_fraction_genome"),
                      "A diploid normal sits at 0.5. Copy-number changes and LOH shift whole segments away from 0.5 "
                      "(mirrored if the phase is correct over long distances); jumps between mirrored levels inside a "
                      "segment are long-range switch errors."))
        R.table(b[["chrom", "bin", 1, 2, "frac"]].rename(columns={1: "H1_reads", 2: "H2_reads", "frac": "H1_fraction"}),
                "14_haplotype_fraction_bins")
    R.add("5 · Haplotagged BAM",
          "Reads assigned to haplotypes with the final phased VCF." +
          (" This is the tumor BAM, so copy-number changes and LOH show as segments of the H1 fraction away from 0.5."
           if mode in ("tumor_only", "tumor_normal") else ""), items)


def truth_runs(ivs):
    """switch-error intervals -> (long-range switches, flips); a flip = two intervals sharing an SNV"""
    longs, flips = [], []
    if not ivs:
        return longs, flips
    ivs = sorted(ivs)
    run = [ivs[0]]
    for prev, cur in zip(ivs, ivs[1:]):
        if prev[1] - cur[0] in (0, 1):
            run.append(cur)
            continue
        longs, flips = _close(run, longs, flips)
        run = [cur]
    return _close(run, longs, flips)


def _close(run, longs, flips):
    for i in range(0, len(run) - 1, 2):
        flips.append(run[i][1])
    if len(run) % 2:
        longs.append(((run[0][0] + run[-1][1]) / 2))
    return longs, flips


def section_assembly(R, d, chroms, lens, kpi, bin_mb=1, min_hapq=20):
    bl = read_tsv(os.path.join(d, "asm.by_length.tsv"))
    if bl is None or not len(bl):
        return
    items = []
    classes = [("H1", H1, "H1"), ("H2", H2, "H2"), (f"HapQ < {min_hapq}", "#e1e0d9", f"HapQ 1–{min_hapq - 1}"),
               ("tie (HapQ 0)", UNTAGGED, "tie (HapQ 0)"), ("unmapped", "#8a8984", "unmapped")]
    labs = ["<500", "500–1k", "1–2k", "2–5k", "5–10k", "10–20k", "20–50k", ">50k"]
    p = bl.pivot_table(index="length_bin", columns="class", values="reads", aggfunc="sum").reindex(labs).fillna(0)
    p = p[p.sum(axis=1) > 0]
    for k, _, _ in classes:
        if k not in p:
            p[k] = 0
    tot = p.sum().sum()
    assigned = 100 * (p["H1"].sum() + p["H2"].sum()) / tot
    kpi.append(("Reads assigned via assembly", f"{assigned:.1f}%",
                f"H1 : H2 = {p['H1'].sum() / max(p['H2'].sum(), 1):.3f}"))
    pct = p.div(p.sum(axis=1), axis=0) * 100
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.1), gridspec_kw={"width_ratios": [1.4, 1]})
    x = np.arange(len(p))
    bottom = np.zeros(len(p))
    for k, col, lab in classes:
        axes[0].bar(x, pct[k].values, bottom=bottom, color=col, width=0.62, label=lab, edgecolor=SURFACE, lw=1)
        bottom += pct[k].values
    for xi, n in zip(x, p.sum(axis=1).values):
        axes[0].text(xi, 101, f"{n / 1e3:,.0f}k" if n >= 1e3 else f"{n:.0f}", ha="center", va="bottom", fontsize=7.5,
                     color=INK2)
    axes[0].set_xticks(x, p.index)
    axes[0].set_ylim(0, 108)
    axes[0].set_xlabel("read length (bp)")
    axes[0].set_ylabel("% reads")
    axes[0].grid(axis="x", visible=False)
    axes[0].set_title("Haplotype assignment by read length (n above)")
    legend_below(axes[0], ncol=5)
    hq = read_tsv(os.path.join(d, "asm.hapq.tsv"))
    if hq is not None and len(hq):
        axes[1].bar(hq.hapq, hq.reads, width=0.9, color=SERIES[0])
        axes[1].axvline(min_hapq - 0.5, color=INK2, lw=1, ls=(0, (3, 2)))
        axes[1].set_yscale("log")
        axes[1].set_xlim(-1, 61)
        axes[1].set_xlabel("HapQ (HipHap)")
        axes[1].set_ylabel("reads (log)")
        axes[1].set_title(f"Haplotype confidence (dashed = HapQ {min_hapq})")
    fig.tight_layout()
    items.append(("fig", R.fig(fig, "18_assembly_assignment"),
                  "HipHap compares each read's alignments to hap1 and hap2 and gives a Phred-scaled confidence "
                  "(HapQ). Reads that align equally well to both (HapQ 0) cross no het site; that is more common "
                  "for short fragments. Only reads at or above the HapQ threshold are tagged."))
    R.table(p.reset_index(), "18_assembly_assignment_by_length")

    bins = read_tsv(os.path.join(d, "asm.bins.tsv"))
    agree = read_tsv(os.path.join(d, "asm.vs_vcf_haplotag.tsv"))
    if bins is not None and len(bins):
        bins = bins[bins.chrom.isin(chroms)]
        offs, o = {}, 0
        for c in chroms:
            offs[c] = o
            o += lens.get(c, 0)
        binsize = float(bin_mb) * 1e6
        b = bins[bins.hp.isin([1, 2])].pivot_table(index=["chrom", "bin"], columns="hp", values="reads",
                                                   aggfunc="sum").fillna(0)
        for h in (1, 2):
            if h not in b:
                b[h] = 0
        b = b[(b[1] + b[2]) >= 20].reset_index()
        rows = 2 if agree is not None and len(agree) else 1
        fig, axes = plt.subplots(rows, 1, figsize=(11, 2.6 * rows), sharex=True, squeeze=False)
        panels = [(axes[0][0], b.assign(f=b[1] / (b[1] + b[2])), "f", "H1 / (H1 + H2)",
                   f"Assembly H1 read fraction along the genome ({bin_mb:g} Mb bins)")]
        if rows == 2:
            g = agree[agree.chrom.isin(chroms)].groupby(["chrom", "bin"])[["same", "opposite"]].sum().reset_index()
            g = g[(g.same + g.opposite) >= 20]
            g["f"] = g.same / (g.same + g.opposite)
            panels.append((axes[1][0], g, "f", "same HP (fraction)",
                           "Agreement with the VCF-based haplotags (0 or 1 = consistent, 0.5 = random)"))
            per = agree[agree.chrom.isin(chroms)].groupby(["chrom", "ps"])[["same", "opposite"]].sum()
            per["n"] = per.same + per.opposite
            per["conc"] = per[["same", "opposite"]].max(axis=1) / per.n
            pc = per.groupby("chrom").apply(lambda t: (t.conc * t.n).sum() / t.n.sum()).reindex(chroms)
            both = int(per.n.sum())
            kpi.append(("Assembly vs VCF haplotags", f"{100 * (per.conc * per.n).sum() / both:.1f}%",
                        f"same orientation, {both:,} reads tagged by both"))
            R.table(pd.DataFrame({"chrom": chroms, "agreement_pct": (100 * pc).round(3).values}),
                    "19_assembly_vs_vcf_haplotag")
        for ax, t, col, yl, title in panels:
            for k, c in enumerate(chroms):
                if k % 2:
                    ax.axvspan(offs[c] / 1e6, (offs[c] + lens.get(c, 0)) / 1e6, color=TRACK, lw=0)
            gpos = [(offs[c] + (k + 0.5) * binsize) / 1e6 for c, k in zip(t.chrom, t.bin)]
            ax.scatter(gpos, t[col], s=3, color=SERIES[0], lw=0)
            ax.axhline(0.5, color=INK2, lw=1, ls=(0, (3, 2)))
            ax.set_ylim(-0.02, 1.02)
            ax.set_xlim(0, o / 1e6)
            ax.grid(False)
            ax.set_ylabel(yl)
            ax.set_title(title)
        axes[-1][0].set_xticks([(offs[c] + lens.get(c, 0) / 2) / 1e6 for c in chroms], [c.replace("chr", "") for c in chroms])
        fig.tight_layout()
        items.append(("fig", R.fig(fig, "19_assembly_genome"),
                      "Top: like the VCF-based plot, but from the assembly assignment (no variant calling or "
                      "statistical phasing involved). Bottom: per bin, the share of reads that both methods put on "
                      "the same haplotype. Jumps between 0 and 1 inside a chromosome are switch errors in one of the "
                      "two: in the phased VCF, or between contigs of an assembly that is not phased chromosome-wide."))

    cells = os.path.join(d, "asm.per_cell.tsv.gz")
    if os.path.exists(cells):
        c = pd.read_csv(cells, sep="\t")
        pc = c.groupby("cell")[["H1", "H2", "unassigned"]].sum()
        pc["assigned"] = pc.H1 + pc.H2
        fig, ax = plt.subplots(figsize=(5.5, 3.0))
        ax.hist(pc.assigned.clip(lower=1), bins=np.logspace(0, np.log10(pc.assigned.max() + 1), 50), color=SERIES[0])
        ax.set_xscale("log")
        ax.set_xlabel("haplotype-assigned reads per cell (log)")
        ax.set_ylabel("cells")
        ax.set_title(f"Assigned reads per cell (n = {len(pc):,})")
        items.append(("fig", R.fig(fig, "20_assembly_per_cell"),
                      "Per-cell H1 / H2 read counts per chromosome are in 05_haplotag/assembly/asm.per_cell.tsv.gz."))
    R.add("6 · Haplotagging with the diploid assembly (under development)",
          "Optional (--hap1 / --hap2), under development: every read is aligned to both assembly haplotypes and "
          "HipHap assigns it to the better-supported one.", items)


def section_truth(R, d, chroms, lens, ids, colors, combos, kpi):
    tabs = {i: read_tsv(f) for i, f in by_suffix(d, ".truth.tsv").items()}
    tabs = {i: t for i, t in tabs.items() if t is not None and len(t)}
    if not tabs:
        return
    order = [i for i in ids if i in tabs]
    items, rows = [], []
    beds = {i: read_tsv(os.path.join(d, f"{i}.truth_switches.bed"), header=None, usecols=[0, 1, 2],
                        names=["chrom", "s", "e"]) for i in order}
    per = {}
    for i in order:
        t = tabs[i].set_index("chromosome").reindex(chroms)
        per[i] = t
        b = beds.get(i)
        nl = nf = 0
        if b is not None:
            for c in chroms:
                lo, fl = truth_runs([tuple(x) for x in b.loc[b.chrom == c, ["s", "e"]].to_numpy()])
                nl, nf = nl + len(lo), nf + len(fl)
        pairs = t.all_assessed_pairs.sum()
        rows.append(dict(method=pretty(i), assessed_pairs=int(pairs), switches=int(t.all_switches.sum()),
                         switch_rate_pct=round(100 * t.all_switches.sum() / pairs, 4) if pairs else np.nan,
                         long_range_switches=nl, flips=nf,
                         blockwise_hamming_pct=round(100 * t.blockwise_hamming.sum() / t.covered_variants.sum(), 3)
                         if "blockwise_hamming" in t and t.covered_variants.sum() else np.nan))
    tab = pd.DataFrame(rows)
    R.table(tab, "16_truth_summary")
    items.append(("table", tab, "Against the truth from the assembly (confident regions, SNVs only). Block-wise "
                                "Hamming = % of SNVs on the wrong haplotype within each phase block."))
    fin = tab[[i in combos for i in order]]
    if len(fin):
        best = fin.sort_values("blockwise_hamming_pct").iloc[0]
        kpi.append(("Hamming vs assembly truth", f"{best.blockwise_hamming_pct:.2f}%", f"best: {best.method}"))

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.1))
    x = np.arange(len(chroms))
    for i in order:
        t = per[i]
        ls = (0, (3, 2)) if i.endswith("_reads") else "-"
        axes[0].plot(x, 100 * t.all_switches / t.all_assessed_pairs, color=colors.get(i, OTHER), ls=ls,
                     marker="o", ms=3.5, lw=1.6, label=pretty(i))
        if "blockwise_hamming_rate" in t:
            axes[1].plot(x, 100 * t.blockwise_hamming_rate, color=colors.get(i, OTHER), ls=ls, marker="o", ms=3.5,
                         lw=1.6, label=pretty(i))
    for ax, yl, ti in [(axes[0], "switch rate (%)", "Switch error rate per chromosome"),
                       (axes[1], "block-wise Hamming (%)", "SNVs on the wrong haplotype")]:
        ax.set_xticks(x, [c.replace("chr", "") for c in chroms], fontsize=7.5)
        ax.set_ylabel(yl)
        ax.grid(axis="x", visible=False)
        ax.set_title(ti)
    legend_below(axes[0], ncol=2)
    fig.tight_layout()
    items.append(("fig", R.fig(fig, "16_truth_per_chrom"),
                  "Dashed = read-only blocks (short, so few long-range errors are possible), solid = hybrid."))

    # orientation mosaic of the hybrid results along each chromosome
    mos = [i for i in order if i in combos and not i.endswith("_none") and beds.get(i) is not None]
    if mos:
        xmax = lens.reindex(chroms).max() / 1e6
        fig, axes = plt.subplots(1, len(mos), figsize=(6.0 * len(mos), 0.24 * len(chroms) + 1.6), sharey=True,
                                 squeeze=False)
        for ax, i in zip(axes[0], mos):
            b = beds[i]
            for y, c in enumerate(chroms):
                L = lens.get(c, 0)
                lo, fl = truth_runs([tuple(v) for v in b.loc[b.chrom == c, ["s", "e"]].to_numpy()])
                edges = [0] + sorted(lo) + [L]
                seg = np.diff(edges)
                # majority orientation (by length) = "like the truth"; the other one = haplotypes swapped
                even = seg[0::2].sum() >= seg[1::2].sum()
                for k, (a, e) in enumerate(zip(edges[:-1], edges[1:])):
                    swapped = (k % 2 == 0) != even
                    ax.barh(y, (e - a) / 1e6, left=a / 1e6, height=0.62, color=SERIES[1] if swapped else SERIES[0], lw=0)
                if fl:
                    ax.vlines(np.array(fl) / 1e6, y - 0.5, y - 0.33, color=INK, lw=0.5)
                h = per[i].loc[c, "blockwise_hamming_rate"] if "blockwise_hamming_rate" in per[i] else np.nan
                if np.isfinite(h):
                    ax.text(xmax * 1.03, y, f"{100 * h:.0f}%", va="center", fontsize=8, color=INK2)
            ax.set_title(pretty(i))
            ax.set_xlim(0, xmax * 1.12)
            ax.set_ylim(len(chroms) - 0.4, -0.9)
            ax.set_xlabel("position (Mb)")
            ax.grid(axis="y", visible=False)
        axes[0][0].set_yticks(range(len(chroms)), [c.replace("chr", "") for c in chroms])
        fig.legend(handles=[Patch(color=SERIES[0], label="phased like the truth (majority orientation)"),
                            Patch(color=SERIES[1], label="haplotypes swapped")],
                   loc="lower left", ncol=2, bbox_to_anchor=(0.01, -0.04), frameon=False)
        fig.tight_layout(rect=(0, 0.04, 1, 1))
        items.append(("fig", R.fig(fig, "17_truth_mosaic"),
                      "Each long-range switch flips the orientation; black ticks = single-SNV flips; right = block-wise "
                      "Hamming per chromosome. Regions without truth SNVs (e.g. centromeres) are not marked."))
    R.add("7 · Comparison with the assembly truth",
          "Optional: the phased VCFs compared with a truth set from a haplotype-resolved diploid assembly of the same "
          "individual (dipcall), with WhatsHap compare.", items)


def section_cells(R, d):
    q = read_tsv(os.path.join(d, "single_cell_allele_qc.tsv"))
    if q is None or not len(q):
        return
    fig, axes = plt.subplots(1, 2, figsize=(11, 2.9))
    axes[0].hist(q.covered_snps.clip(lower=1), bins=np.logspace(0, np.log10(q.covered_snps.max() + 1), 50),
                 color=SERIES[0])
    axes[0].set_xscale("log")
    axes[0].set_xlabel("covered phased SNPs per cell (log)")
    axes[0].set_ylabel("cells")
    axes[0].set_title(f"Phased SNPs covered per cell (n = {len(q):,} cells)")
    axes[1].scatter(q.total_depth.clip(lower=1), q.covered_snps.clip(lower=1), s=4, color=SERIES[0], lw=0)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("total allele depth")
    axes[1].set_ylabel("covered SNPs")
    axes[1].set_title("Depth vs covered SNPs")
    fig.tight_layout()
    desc = q[["covered_snps", "total_depth", "median_cov_per_covered_snp"]].describe().T.reset_index()
    R.add("8 · Single-cell allele counts", "cellsnp-lite on the final phased SNPs (input for ASCAT.sc).",
          [("fig", R.fig(fig, "15_cell_qc"), ""), ("table", desc.round(1), "")])


# ---- HTML ----------------------------------------------------------------------------------------
CSS = """
:root{--bg:#f7f7f5;--card:#ffffff;--ink:#0b0b0b;--ink2:#52514e;--muted:#8a8984;--line:#e4e3de;--accent:#2a78d6}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#121211;--card:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--muted:#8f8e88;--line:#2e2d2a;--accent:#3987e5}}
:root[data-theme="dark"]{--bg:#121211;--card:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--muted:#8f8e88;--line:#2e2d2a;--accent:#3987e5}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
main{max-width:1180px;margin:0 auto;padding:28px 16px 60px}
h1{font-size:26px;margin:0 0 4px}h2{font-size:18px;margin:40px 0 6px;padding-top:8px;border-top:1px solid var(--line)}
.sub{color:var(--ink2);margin:0 0 18px}.intro{color:var(--ink2);margin:0 0 14px;max-width:820px}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin:18px 0}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}
.kpi .l{font-size:12px;color:var(--ink2)}.kpi .v{font-size:26px;font-weight:650;margin:2px 0;font-variant-numeric:tabular-nums}.kpi .n{font-size:12px;color:var(--muted)}
figure{margin:14px 0 22px;background:#fff;border:1px solid var(--line);border-radius:10px;padding:12px}
figure img{width:100%;height:auto;display:block}figcaption{color:#52514e;font-size:12.5px;margin-top:8px;max-width:900px}
.tw{overflow-x:auto;margin:10px 0 22px;background:var(--card);border:1px solid var(--line);border-radius:10px}
table{border-collapse:collapse;width:100%;font-size:12.5px;font-variant-numeric:tabular-nums}
th,td{padding:7px 12px;text-align:right;border-bottom:1px solid var(--line);white-space:nowrap}
th:first-child,td:first-child{text-align:left}th{color:var(--ink2);font-weight:600}tr:last-child td{border-bottom:none}
.cap{color:var(--ink2);font-size:12.5px;padding:8px 12px 0}
nav{display:flex;flex-wrap:wrap;gap:6px 14px;font-size:13px;margin:6px 0 0}nav a{color:var(--accent);text-decoration:none}
details{margin-top:40px;color:var(--ink2)}pre{white-space:pre-wrap;font-size:12px;background:var(--card);border:1px solid var(--line);border-radius:8px;padding:12px}
"""


def img64(path):
    with open(path, "rb") as fh:
        return base64.b64encode(fh.read()).decode()


def write_html(R, info, kpi, path):
    title = f"Phasing report · {html.escape(str(info.get('sample', '')))}"
    parts = [f"<!doctype html><html lang='en'><head><meta charset='utf-8'>"
             f"<meta name='viewport' content='width=device-width,initial-scale=1'><title>{title}</title>"
             f"<style>{CSS}</style></head><body><main>",
             f"<h1>{title}</h1>",
             f"<p class='sub'>{html.escape(str(info.get('variant_calls', '')))} · "
             f"{len(info.get('chroms', []))} chromosomes · merge: {html.escape(str(info.get('hybrid_merge', '')))} · "
             f"run {html.escape(str(info.get('run_name', '')))} ({html.escape(str(info.get('started', ''))[:16])})</p>"]
    parts.append("<nav>" + "".join(f"<a href='#s{i}'>{html.escape(t)}</a>" for i, (t, _, _) in enumerate(R.sections)) + "</nav>")
    if kpi:
        parts.append("<div class='kpis'>" + "".join(
            f"<div class='kpi'><div class='l'>{html.escape(l)}</div><div class='v'>{html.escape(v)}</div>"
            f"<div class='n'>{html.escape(n)}</div></div>" for l, v, n in kpi) + "</div>")
    for i, (t, intro, items) in enumerate(R.sections):
        parts.append(f"<h2 id='s{i}'>{html.escape(t)}</h2>")
        if intro:
            parts.append(f"<p class='intro'>{html.escape(intro)}</p>")
        for kind, obj, cap in items:
            if kind == "fig":
                parts.append(f"<figure><img alt='{html.escape(cap or os.path.basename(obj))}' "
                             f"src='data:image/png;base64,{img64(obj)}'>"
                             + (f"<figcaption>{html.escape(cap)}</figcaption>" if cap else "") + "</figure>")
            else:
                parts.append("<div class='tw'>" + (f"<div class='cap'>{html.escape(cap)}</div>" if cap else "")
                             + obj.to_html(index=False, border=0, na_rep="–", escape=True) + "</div>")
    parts.append("<details><summary>Run parameters</summary><pre>" + html.escape(json.dumps(info, indent=1)) + "</pre></details>")
    parts.append("</main></body></html>")
    with open(path, "w") as fh:
        fh.write("\n".join(parts))


def main():
    a = ap()
    d = a.data
    info = {}
    if os.path.exists(os.path.join(d, "run_info.json")):
        info = json.load(open(os.path.join(d, "run_info.json")))
    lens = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], names=["c", "l"]).set_index("c").l
    chroms = info.get("chroms") or [c for c in lens.index if re.fullmatch(r"(chr)?\d+", c)]
    combos = info.get("combos") or sorted(by_suffix(d, ".tsv", "orientation_"))
    reads_ids = sorted({i for i in by_suffix(d, ".phase_stats.tsv") if i.endswith("_reads")})
    ids = combos + reads_ids
    # colour follows the entity: fixed slot per method, never re-assigned
    colors = {i: (SERIES[k] if k < len(SERIES) else OTHER) for k, i in enumerate(ids)}
    primary = info.get("haplotag_combo") or (combos[0] if combos else None)

    R = Report(a.out)
    R.real_gaps = None
    kpi = []
    section_variants(R, d, a, chroms, lens, kpi, info)
    section_completeness(R, d, chroms, lens, ids, colors, primary, kpi)
    section_orientation(R, d, chroms, lens, combos, colors, kpi)
    section_junctions(R, d, combos, colors, kpi)
    section_haplotag(R, d, chroms, lens, kpi, primary, info.get("haplotag_tool", "whatshap"), info.get("haplotag_bin_mb", 1),
                     info.get("mode", "normal"))
    section_tumor_phasing(R, d, chroms, lens, kpi)
    section_assembly(R, d, chroms, lens, kpi, info.get("haplotag_bin_mb", 1), info.get("asm_min_hapq", 20))
    section_truth(R, d, chroms, lens, ids, colors, combos, kpi)
    section_cells(R, d)
    write_html(R, info, kpi, os.path.join(a.out, "phasing_report.html"))
    print("wrote", os.path.join(a.out, "phasing_report.html"))


if __name__ == "__main__":
    main()
