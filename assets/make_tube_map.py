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

# ---- colours: one per line, tool names in TOOL ---------------------------------------------------
SHARED = "#1B2944"      # path every run takes
WHATSHAP = "#2a78d6"
LONGPHASE = "#1baf7a"
SHAPEIT4 = "#eb6834"
BEAGLE = "#eda100"
QC = "#6250d6"
CELLS = "#e87ba4"
ASM = "#e34948"
TOP = -170                # extra room above row 1 for the assembly line
TOOL = "#1c7c54"
INK = "#0b0b0b"

W, H = 1850, 1080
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


def track(ax, pts, color, dashed=False, z=2, lw=LW):
    ax.add_patch(PathPatch(rounded(pts), fill=False, edgecolor=color, lw=lw, capstyle="butt",
                           joinstyle="round", zorder=z, linestyle=(0, (1.4, 0.9)) if dashed else "-"))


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


def label(ax, x, y, text, tools="", va="bottom", ha="center"):
    """station name (black) + tools (green) as one block anchored at (x, y)"""
    lines = text.split("\n") + (tools.split("\n") if tools else [])
    n = len(text.split("\n")) if text else 0
    if not text:
        lines = tools.split("\n")
    lh = 21
    y0 = y - (len(lines) - 1) * lh if va == "bottom" else y - (len(lines) - 1) * lh / 2 if va == "center" else y
    for i, t in enumerate(lines):
        ax.text(x, y0 + i * lh, t, ha=ha, va="center", fontsize=12.5, fontweight="bold", zorder=11,
                color=INK if i < n else TOOL)


def stop(ax, x, y):
    ax.add_patch(Circle((x, y), 15, facecolor="white", edgecolor=INK, lw=4.5, zorder=10))


def end_bar(ax, x, y, vertical):
    if vertical:
        ax.plot([x - 26, x + 26], [y, y], color=INK, lw=6, solid_capstyle="butt", zorder=3)
    else:
        ax.plot([x, x], [y - 26, y + 26], color=INK, lw=6, solid_capstyle="butt", zorder=3)


def main():
    plt.rcParams.update({"font.family": ["Arial", "Helvetica", "DejaVu Sans"]})
    fig = plt.figure(figsize=(W / 100, (H - TOP) / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, TOP)
    ax.axis("off")

    Y1, Y2 = 380, 820        # main rows
    UP, DN = 280, 480        # the two method tracks around row 1
    XR = 1500                # right-hand turn
    QY = 650                 # QC line

    # ---------------- tracks
    # Coloured tracks leave and rejoin the shared line horizontally (60 px stubs) and the shared
    # line is drawn on top (z=4), so every split / merge is a smooth bend without cut ends.
    def fork(x0, x1, color, y):
        track(ax, [(x0, Y1), (x0 + 60, Y1), (x0 + 125, y), (x1 - 125, y), (x1 - 60, Y1), (x1, Y1)], color)

    fork(570, 950, WHATSHAP, UP)
    fork(570, 950, LONGPHASE, DN)
    fork(980, 1360, SHAPEIT4, UP)
    fork(980, 1360, BEAGLE, DN)
    # shared line ends exactly where the bends start (stub end - 30 px corner radius); slightly wider to
    # cover the anti-aliased edges of the stubs underneath
    track(ax, [(110, Y1), (600, Y1)], SHARED, z=4, lw=LW + 1.5)
    track(ax, [(920, Y1), (1010, Y1)], SHARED, z=4, lw=LW + 1.5)
    track(ax, [(1330, Y1), (XR, Y1), (XR, Y2), (430, Y2)], SHARED, z=4, lw=LW + 1.5)
    track(ax, [(XR, 560), (XR, 600), (XR - 60, QY), (760, QY), (700, Y2)], QC, z=1)
    track(ax, [(XR, 690), (1660, 690), (1660, 1000), (1580, 1000)], CELLS, dashed=True, z=1)
    # optional: haplotagging by mapping the reads to the diploid assembly
    YA = -20
    track(ax, [(278, Y1), (278, YA), (1700, YA)], ASM, dashed=True, z=1)   # leaves after the duplicate filter
    track(ax, [(760, -78), (760, YA)], ASM, z=1)
    for x, name, tool in [(430, "Reads to FASTQ\n(tags kept)", "samtools fastq"),
                          (760, "Map to hap1 and\nto hap2 separately", "minimap2 ×2"),
                          (1080, "Assign haplotype\n+ confidence (HapQ)", "HipHap"),
                          (1400, "Tag GRCh38 BAM", "HP + hq, HapQ ≥ 20")]:
        stop(ax, x, YA)
        label(ax, x, YA + 32, name, tool, va="top")
    file_icon(ax, 760, -118, "FASTA")
    label(ax, 698, -118, "haplotype-resolved\nassembly (hap1, hap2)", va="center", ha="right")
    end_bar(ax, 1700, YA, False)
    file_icon(ax, 1752, YA, "BAM")
    label(ax, 1752, YA + 58, "assembly-\nhaplotagged BAM", va="top")
    track(ax, [(345, Y1), (345, 245)], SHARED, z=1)                 # Clair3 VCF out
    track(ax, [(XR, 560), (1580, 560)], SHARED, z=1)                # phased VCF out
    track(ax, [(1330, Y2), (1330, 880)], SHARED, z=1)               # haplotagged BAM out

    # ---------------- row 1
    file_icon(ax, 70, Y1, "BAM")
    label(ax, 70, Y1 + 58, "long-read BAM\n(CB tags)", va="top")
    for x, name, tool in [(210, "Duplicate\nfilter", "samtools"), (345, "Variant\ncalling", "Clair3"),
                          (495, "Germline het\nSNP filter", "bcftools")]:
        stop(ax, x, Y1)
        label(ax, x, Y1 + 32, name, tool, va="top")
    end_bar(ax, 345, 245, True)
    file_icon(ax, 345, 193, "VCF")
    label(ax, 400, 190, "Clair3\nvariants", va="center", ha="left")

    ax.text(760, UP - 75, "Read-based phasing", ha="center", fontsize=14.5, fontweight="bold", color=INK)
    ax.text(1170, UP - 75, "Population phasing", ha="center", fontsize=14.5, fontweight="bold", color=INK)
    ax.text(1170, UP - 54, "1kGP panel + genetic maps", ha="center", fontsize=11.5, color="#52514e")
    for x, y, tool, va in [(760, UP, "WhatsHap", "bottom"), (760, DN, "LongPhase", "top"),
                           (1170, UP, "SHAPEIT4 --use-PS", "bottom"), (1170, DN, "Beagle 5", "top")]:
        stop(ax, x, y)
        label(ax, x, y - 30 if va == "bottom" else y + 32, "", tool, va=va)

    stop(ax, 1415, Y1)
    label(ax, 1415, Y1 - 30, "Hybrid merge", "block orientation\nor WhatsHap")

    # ---------------- right side: phased VCF + single-cell branch
    stop(ax, XR, 560)
    label(ax, XR - 26, 560, "Chromosome-scale\nphased VCF", "bcftools concat", va="center", ha="right")
    end_bar(ax, 1580, 560, False)
    file_icon(ax, 1632, 560, "VCF")
    for y, name, tool in [(790, "Allele counts\nper cell", "cellsnp-lite"), (900, "ASCAT.sc\ntables", "R")]:
        stop(ax, 1660, y)
        label(ax, 1686, y, name, tool, va="center", ha="left")
    end_bar(ax, 1580, 1000, False)
    file_icon(ax, 1528, 1000, "TSV")
    label(ax, 1528, 938, "per-cell\nallele counts")

    # ---------------- QC line
    for x, name, tool in [(1345, "Junction test", "masked block joins"),
                          (1110, "Phase stats &\nreads vs final", "WhatsHap stats / compare"),
                          (870, "Assembly truth\n(optional)", "dipcall + WhatsHap")]:
        stop(ax, x, QY)
        label(ax, x, QY - 30, name)
        ax.text(x, QY + 32, tool, ha="center", va="center", fontsize=12.5, fontweight="bold", color=TOOL)

    # ---------------- row 2 (right -> left)
    stop(ax, 1330, Y2)
    label(ax, 1330, Y2 - 30, "Haplotag reads", "WhatsHap or LongPhase")
    end_bar(ax, 1330, 880, True)
    file_icon(ax, 1330, 932, "BAM")
    label(ax, 1330, 990, "Haplotagged BAM", va="top")
    stop(ax, 1120, Y2)
    label(ax, 1120, Y2 - 30, "H1 / H2 read\ncounts", "samtools")
    stop(ax, 700, Y2)
    label(ax, 700, Y2 + 32, "Truth-free QC\nreport", "Python / matplotlib", va="top")
    end_bar(ax, 430, Y2, False)
    file_icon(ax, 378, Y2, "HTML")
    label(ax, 378, Y2 + 58, "Phasing report\n+ figures, tables", va="top")

    # ---------------- legend + title
    lx, ly = 70, 520
    ax.text(lx, ly, "Legend", fontsize=20, fontweight="bold", color=SHARED, va="center")
    items = [(SHARED, "Shared path", False), (WHATSHAP, "Read phasing: WhatsHap", False),
             (LONGPHASE, "Read phasing: LongPhase", False), (SHAPEIT4, "Population phasing: SHAPEIT4", False),
             (BEAGLE, "Population phasing: Beagle", False), (QC, "QC and benchmarking", False),
             (CELLS, "Optional: single cell (--barcodes)", True),
             (ASM, "Optional: assembly haplotagging (--hap1/--hap2)", True)]
    for i, (c, lab, dsh) in enumerate(items):
        yy = ly + 36 + i * 26
        ax.add_line(Line2D([lx, lx + 60], [yy, yy], color=c, lw=LW * 0.8, solid_capstyle="butt",
                           linestyle=(0, (1.4, 0.9)) if dsh else "-"))
        ax.text(lx + 74, yy, lab, va="center", fontsize=12, fontweight="bold", color=INK)
    ax.text(70, 985, "hybridphase", fontsize=34, fontweight="bold", color=SHARED, va="center")

    fig.savefig(OUT + ".svg", facecolor="white")
    fig.savefig(OUT + ".png", facecolor="white", dpi=150)
    print("wrote", OUT + ".svg", OUT + ".png")


if __name__ == "__main__":
    main()
