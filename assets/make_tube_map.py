#!/usr/bin/env python3
"""
Draws the metro / tube map of the pipeline (assets/hybridphase_tube_map.svg + .png).

Edit STATIONS / LINES below when the pipeline changes and re-run:
    python3 assets/make_tube_map.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon
from matplotlib.path import Path

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hybridphase_tube_map")

# ---- colours: one per line; a station's tool names are written in its line colour ---------------------------------------------------
SHARED = "#2f8f3e"      # path every run takes
WHATSHAP = "#24479b"
LONGPHASE = "#16a3d8"
SHAPEIT4 = "#e07b00"
BEAGLE = "#7b3fa0"
QC = "#d6337a"
CELLS = "#0f8b7d"
ASM = "#c0262d"
TUMOR = "#6d4c41"         # tumor-only lane: ClairS-TO, LongPhase-TO
PAIRED = "#7c8c1d"        # tumor + normal lane: ClairS, LongPhase-S
TOP = -185                # extra room above row 1 for the assembly line
INK = "#0b0b0b"
INPUT = "#777777"

W, H = 1850, 1330
LW = 13                  # track width (pt)


def rounded(points, r=46):
    """polyline -> Path with rounded corners (quadratic Bezier at every inner vertex)"""
    verts, codes = [points[0]], [Path.MOVETO]
    for (x0, y0), (x1, y1), (x2, y2) in zip(points, points[1:], points[2:]):
        d1 = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
        d2 = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
        k1, k2 = min(r, d1 / 2) / d1, min(r, d2 / 2) / d2
        a = (x1 - (x1 - x0) * k1, y1 - (y1 - y0) * k1)
        b = (x1 + (x2 - x1) * k2, y1 + (y2 - y1) * k2)
        verts += [a, (x1, y1), b]
        codes += [Path.LINETO, Path.CURVE3, Path.CURVE3]
    verts.append(points[-1])
    codes.append(Path.LINETO)
    return Path(verts, codes)


def track(ax, pts, color, z=2, lw=LW):
    ax.add_patch(PathPatch(rounded(pts), fill=False, edgecolor=color, lw=lw, capstyle="butt",
                           joinstyle="round", zorder=z))


def file_icon(ax, x, y, label, w=74, h=84):
    """document with a folded corner and a black label band, centred on (x, y)"""
    l, t, f = x - w / 2, y - h / 2, 18
    ax.add_patch(Polygon([(l, t), (l + w - f, t), (l + w, t + f), (l + w, t + h), (l, t + h)], closed=True,
                         facecolor="white", edgecolor=INK, lw=3, zorder=12, joinstyle="round"))
    ax.add_patch(Polygon([(l + w - f, t), (l + w - f, t + f), (l + w, t + f)], closed=True,
                         facecolor="white", edgecolor=INK, lw=3, zorder=13, joinstyle="round"))
    ax.add_patch(FancyBboxPatch((l - 8, y - 15), w + 16, 30, boxstyle="round,pad=0,rounding_size=5",
                                facecolor=INK, edgecolor=INK, zorder=14))
    ax.text(x, y, label, ha="center", va="center", color="white", fontsize=13, fontweight="bold", zorder=15)


def label(ax, x, y, text, tools="", va="bottom", ha="center", color=SHARED):
    """station name (black) + tools (line colour) as one block anchored at (x, y)"""
    lines = text.split("\n") + (tools.split("\n") if tools else [])
    n = len(text.split("\n")) if text else 0
    if not text:
        lines = tools.split("\n")
    lh = 21
    y0 = y - (len(lines) - 1) * lh if va == "bottom" else y - (len(lines) - 1) * lh / 2 if va == "center" else y
    for i, t in enumerate(lines):
        ax.text(x, y0 + i * lh, t, ha=ha, va="center", fontsize=12.5, fontweight="bold", zorder=11,
                color=INK if i < n else color)


def stop(ax, x, y, optional=False):
    ax.add_patch(Circle((x, y), 15, facecolor="white", edgecolor=INK, lw=4.5 if not optional else 3.5, zorder=10,
                        linestyle=(0, (1.6, 1.2)) if optional else "-"))


def file_in(ax, x, y):
    ax.add_patch(Circle((x, y), 15, facecolor=INPUT, edgecolor=INK, lw=4.5, zorder=10))


def interchange(ax, x, y0, y1):
    """pill-shaped station that several parallel lines pass through (y0 < y1 = line centres)"""
    ax.add_patch(FancyBboxPatch((x - 15, y0 - 15), 30, y1 - y0 + 30, boxstyle="round,pad=0,rounding_size=15",
                                facecolor="white", edgecolor=INK, lw=4.5, zorder=10))


def end_bar(ax, x, y, vertical):
    if vertical:
        ax.plot([x - 26, x + 26], [y, y], color=INK, lw=6, solid_capstyle="butt", zorder=3)
    else:
        ax.plot([x, x], [y - 26, y + 26], color=INK, lw=6, solid_capstyle="butt", zorder=3)


def main():
    plt.rcParams.update({"font.family": ["DejaVu Sans"]})
    fig = plt.figure(figsize=(W / 100, (H - TOP) / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, TOP)
    ax.axis("off")

    Y1, Y2 = 380, 820        # main rows
    YT, YP = 230, 530        # mode lanes beside the normal / shared lane (tumor-only above, tumor + normal below)
    UP, DN = 305, 455        # WhatsHap / LongPhase fork of the normal lane
    PU, PD = 280, 480        # SHAPEIT4 / Beagle fork
    XR = 1500                # right-hand turn
    QY = 685                 # QC line
    XC, XF, XRP = 360, 560, 800   # variant calling, het filter, read phasing

    # ---------------- tracks
    # Coloured tracks leave and rejoin the shared line horizontally (60 px stubs) and the shared
    # line is drawn on top (z=4), so every split / merge is a smooth bend without cut ends.
    def fork(x0, x1, color, y):
        track(ax, [(x0, Y1), (x0 + 60, Y1), (x0 + 125, y), (x1 - 125, y), (x1 - 60, Y1), (x1, Y1)], color)

    # the mode is set by the input: --sample_type tumor (tumor only) or --normal_bam (tumor + normal)
    for y, c in [(YT, TUMOR), (YP, PAIRED)]:
        track(ax, [(240, Y1), (268, Y1), (325, y), (930, y), (990, Y1), (1020, Y1)], c)
    fork(640, 960, WHATSHAP, UP)
    fork(640, 960, LONGPHASE, DN)
    fork(1050, 1370, SHAPEIT4, PU)
    fork(1050, 1370, BEAGLE, PD)
    # shared line ends exactly where the bends start (stub end - 30 px corner radius); slightly wider to
    # cover the anti-aliased edges of the stubs underneath
    track(ax, [(148, Y1), (670, Y1)], SHARED, z=4, lw=LW + 1.5)
    track(ax, [(930, Y1), (1080, Y1)], SHARED, z=4, lw=LW + 1.5)
    track(ax, [(1340, Y1), (XR, Y1), (XR, Y2), (470, Y2)], SHARED, z=4, lw=LW + 1.5)
    QB = Y2 - 30             # QC line beside row 2 into the report
    track(ax, [(XR, 560), (XR, 600), (XR - 60, QY), (775, QY), (775, QB), (700, QB)], QC, z=1)
    track(ax, [(XR, 690), (1660, 690), (1660, 1000), (1620, 1000)], CELLS, z=1)
    # tumor + normal: the phased normal VCF + the tumor BAM -> somatic haplotags
    YS = 1060
    track(ax, [(1200, Y2), (1200, YS), (930, YS)], PAIRED, z=1)
    # optional: haplotagging by mapping the reads to the diploid assembly
    YA = -20
    track(ax, [(225, Y1), (225, YA), (1700, YA)], ASM, z=1)   # leaves after the duplicate filter
    track(ax, [(760, -72), (760, YA)], ASM, z=1)
    file_in(ax, 760, -72)
    for x, name, tool in [(450, "Reads to FASTQ\n(tags kept)", "samtools fastq"),
                          (760, "Map to hap1 and\nto hap2 separately", "minimap2 ×2"),
                          (1080, "Assign haplotype\n+ confidence (HapQ)", "HipHap"),
                          (1400, "Tag GRCh38 BAM", "HP + hq, HapQ ≥ 20")]:
        stop(ax, x, YA, optional=True)
        label(ax, x, YA + 32, name, tool, va="top", color=ASM)
    file_icon(ax, 760, -134, "FASTA")
    label(ax, 698, -134, "haplotype-resolved\nassembly (hap1, hap2)", va="center", ha="right")
    end_bar(ax, 1700, YA, False)
    file_icon(ax, 1752, YA, "BAM")
    label(ax, 1752, YA + 58, "assembly-\nhaplotagged BAM", va="top")
    track(ax, [(XR, 560), (1580, 560)], SHARED, z=1)                # phased VCF out
    track(ax, [(1330, Y2), (1330, 880)], SHARED, z=1)               # haplotagged BAM out

    # ---------------- row 1: input, variant calling, het filter
    file_icon(ax, 82, Y1, "BAM")
    file_in(ax, 148, Y1)
    label(ax, 82, Y1 + 58, "normal and/or\ntumor BAM\n(CB tags)", va="top")
    stop(ax, 200, Y1)
    label(ax, 205, Y1 + 32, "Duplicate\nfilter", "samtools", va="top")
    # one station per lane: a run takes exactly one lane, chosen by its inputs
    for y, tool, c in [(YT, "ClairS-TO", TUMOR), (Y1, "Clair3", SHARED), (YP, "ClairS", PAIRED)]:
        stop(ax, XC, y)
        label(ax, XC, y - 30, "", tool, va="bottom", color=c)
        stop(ax, XF, y)
    label(ax, XC, YP + 32, "", "+ Clair3 (normal)", va="top", color=PAIRED)
    label(ax, XC, YP + 62, "Variant calling", va="top")
    label(ax, XF, YP + 32, "Germline het\nSNP filter", "bcftools", va="top")
    ax.text(340, 140, "one mode per run,\nset by the inputs", ha="center", va="center", fontsize=12,
            fontstyle="italic", fontweight="bold", color="#52514e")

    # ---------------- read phasing: one phaser per mode (normal: WhatsHap and/or LongPhase)
    ax.text(XRP, 140, "Read-based phasing", ha="center", fontsize=14.5, fontweight="bold", color=INK)
    stop(ax, XRP, YT)
    label(ax, XRP, YT - 30, "", "LongPhase-TO\nLOH, purity, ploidy", va="bottom", color=TUMOR)
    stop(ax, XRP, UP)
    label(ax, XRP, UP - 30, "", "WhatsHap", va="bottom", color=WHATSHAP)
    stop(ax, XRP, DN)
    label(ax, XRP, DN + 32, "", "LongPhase*", va="top", color=LONGPHASE)
    stop(ax, XRP, YP)
    label(ax, XRP, YP + 32, "", "LongPhase-S\nphase, normal reads", va="top", color=PAIRED)

    ax.text(1210, PU - 75, "Population phasing", ha="center", fontsize=14.5, fontweight="bold", color=INK)
    ax.text(1210, PU - 54, "1kGP panel + genetic maps", ha="center", fontsize=11.5, color="#52514e")
    for y, tool, va, c in [(PU, "SHAPEIT4 --use-PS", "bottom", SHAPEIT4), (PD, "Beagle 5*", "top", BEAGLE)]:
        stop(ax, 1210, y)
        label(ax, 1210, y - 30 if va == "bottom" else y + 32, "", tool, va=va, color=c)

    stop(ax, 1415, Y1)
    label(ax, 1415, Y1 - 30, "Hybrid merge", "block orientation\nor WhatsHap")

    # ---------------- right side: phased VCF + single-cell branch
    stop(ax, XR, 560)
    label(ax, XR - 26, 560, "Chromosome-scale\nphased VCF", "bcftools concat", va="center", ha="right")
    end_bar(ax, 1580, 560, False)
    file_icon(ax, 1632, 560, "VCF")
    for y, name, tool in [(790, "Allele counts\nper cell", "cellsnp-lite"), (900, "ASCAT.sc\ntables", "R")]:
        stop(ax, 1660, y, optional=True)
        label(ax, 1686, y, name, tool, va="center", ha="left", color=CELLS)
    end_bar(ax, 1620, 1000, False)
    file_icon(ax, 1568, 1000, "TSV")
    label(ax, 1568, 938, "per-cell\nallele counts")

    # ---------------- QC line
    for x, name, tool, opt in [(1390, "Junction test", "masked block joins", False),
                               (1150, "Phase stats &\nreads vs final", "WhatsHap stats / compare", False),
                               (910, "Assembly truth\n(optional)", "dipcall + WhatsHap", True)]:
        stop(ax, x, QY, optional=opt)
        label(ax, x, QY - 30, name)
        ax.text(x, QY + 32, tool, ha="center", va="center", fontsize=12.5, fontweight="bold", color=QC)

    # ---------------- row 2 (right -> left)
    stop(ax, 1330, Y2)
    label(ax, 1330, Y2 - 30, "Haplotag reads", "WhatsHap or LongPhase")
    end_bar(ax, 1330, 880, True)
    file_icon(ax, 1330, 932, "BAM")
    label(ax, 1330, 990, "Haplotagged BAM\n(tumor if paired)", va="top")
    stop(ax, 1120, Y2)
    label(ax, 1120, Y2 - 30, "H1 / H2 read\ncounts", "samtools")
    interchange(ax, 700, QB, Y2)
    label(ax, 700, Y2 + 34, "Truth-free QC\nreport", "Python / matplotlib", va="top")
    end_bar(ax, 495, Y2, False)
    file_icon(ax, 443, Y2, "HTML")
    label(ax, 443, Y2 + 58, "Phasing report\n+ figures, tables", va="top")

    # ---------------- tumor + normal: somatic haplotags of the tumor BAM
    stop(ax, 1060, YS)
    label(ax, 1060, YS - 30, "Somatic haplotags\n+ purity", "LongPhase-S", va="bottom", color=PAIRED)
    end_bar(ax, 930, YS, False)
    file_icon(ax, 878, YS, "BAM")
    label(ax, 878, YS + 58, "somatic-haplotagged\ntumor BAM (HP:Z)", va="top")

    # ---------------- legend + title
    ax.text(70, 975, "hybridphase", fontsize=40, fontweight="bold", color=INK, va="center")
    lx, ly = 70, 1045
    ax.text(lx, ly, "Legend", fontsize=20, fontweight="bold", color=INK, va="center")
    items = [(SHARED, "Normal (default) + shared path", False),
             (TUMOR, "Tumor only (--sample_type tumor)", False),
             (PAIRED, "Tumor + normal (--normal_bam)", False),
             (WHATSHAP, "Read phasing: WhatsHap", False), (LONGPHASE, "Read phasing: LongPhase", False),
             (SHAPEIT4, "Population phasing: SHAPEIT4", False), (BEAGLE, "Population phasing: Beagle", False),
             (QC, "QC and benchmarking", False), (CELLS, "Single cell (--barcodes)", False),
             (ASM, "Assembly haplotagging (--hap1/--hap2)", False)]
    for i, (c, lab, _) in enumerate(items):
        yy = ly + 34 + i * 22
        ax.add_line(Line2D([lx, lx + 60], [yy, yy], color=c, lw=LW * 0.8, solid_capstyle="butt"))
        ax.text(lx + 74, yy, lab, va="center", fontsize=12, fontweight="bold", color=INK)
    sx, sy = 520, ly + 34
    file_in(ax, sx + 14, sy)
    ax.text(sx + 40, sy, "File input", va="center", fontsize=12, fontweight="bold", color=INK)
    ax.plot([sx + 2, sx + 26], [sy + 38, sy + 38], color=INK, lw=6, solid_capstyle="butt")
    ax.plot([sx + 26, sx + 26], [sy + 24, sy + 52], color=INK, lw=6, solid_capstyle="butt")
    ax.text(sx + 40, sy + 38, "File output", va="center", fontsize=12, fontweight="bold", color=INK)
    stop(ax, sx + 14, sy + 76)
    ax.text(sx + 40, sy + 76, "Step", va="center", fontsize=12, fontweight="bold", color=INK)
    stop(ax, sx + 14, sy + 114, optional=True)
    ax.text(sx + 40, sy + 114, "Optional step", va="center", fontsize=12, fontweight="bold", color=INK)
    ax.text(sx, sy + 152, "* not the default\n   of its mode", va="center", fontsize=12, fontweight="bold", color=INK)

    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white", dpi=150)
    print("wrote", OUT + ".svg", OUT + ".png")


if __name__ == "__main__":
    main()
