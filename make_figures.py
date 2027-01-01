"""Figures 1-3 and S1 of the report.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python make_figures.py RESULTS MOVIES
Run membrane_edge.py and recentred_index.py first.
Writes Fig1_workflow, Fig2_blebs, Fig3_quantification and FigS1_edges (.pdf and .png) to RESULTS.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from matplotlib.patches import Rectangle
from scipy import ndimage as ndi, stats

from common import N_FRAMES, SECONDS_PER_FRAME, read_frames, read_table
from compare_fates import MOUSE_EXCESS, analyses, load

ENDO_EXAMPLE, MESO_EXAMPLE = "cell12", "cell11"
LATE_FRAME = 24                                    # frame compared with frame 0 in Figure 1
LAST_SECOND = (N_FRAMES - 1) * SECONDS_PER_FRAME
WIDTH = 6.3                                        # figure width, inches
FATES = ("endoderm", "mesoderm")
COLOUR = {"endoderm": "#0072B2", "mesoderm": "#D55E00"}       # colour-blind safe
MARKER = {"image_2": "s", "Embryos 2": "^", "Embryos 3": "o", "Embryo 5": "D", "DSMO_12": "o", "DSMO_10": "D"}
AMBER, CYAN, GREY = "#ffb000", "#00e5ff", "#555"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 6.8, "axes.titlepad": 3, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "legend.frameon": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.it": "Arial:italic", "mathtext.rm": "Arial",
    "mathtext.cal": "Arial:italic",
})


# ---------- helpers ----------
def panel_letter(ax, letter, dx=0.0, dy=0.012):
    """Bold letter at a fixed distance from the top-left corner of the axes."""
    box = ax.get_position()
    ax.figure.text(box.x0 + dx, box.y1 + dy, letter, fontsize=9, fontweight="bold", va="center", ha="left")


def scale_bar(ax, width, height, um_per_px, um=10):
    length = um / um_per_px
    ax.add_patch(Rectangle((width * 0.95 - length, height * 0.92), length, height * 0.02, color="w", lw=0))


def hide_axes(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)


def stretch(image, percentiles=(1, 99.8), sigma=1.0):
    """Blur slightly and rescale to 0-1 between two percentiles."""
    smooth = ndi.gaussian_filter(image.astype(float), sigma)
    low, high = np.percentile(smooth, percentiles)
    return np.clip((smooth - low) / (high - low), 0, 1)


def angle_axis(ax):
    ax.set_xlim(0, 360)
    ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_xlabel("Angle (°)")


def time_colour(frame):
    return plt.cm.viridis(frame / (N_FRAMES - 1))


def time_bar(fig, cax, ticks):
    mappable = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(0, LAST_SECOND))
    bar = fig.colorbar(mappable, cax=cax, orientation="horizontal")
    bar.set_ticks(ticks)
    return bar


def save(fig, results, name):
    for suffix in ("pdf", "png"):
        fig.savefig(results / f"{name}.{suffix}", dpi=300)
    plt.close(fig)


# ---------- Figure 1: workflow ----------
def polar_axes(ax, labelled):
    ax.set_xticks([0, 180, 360])
    ax.set_xlabel("Angle (°)", labelpad=1)
    ax.set_yticks([0, 10, 20])
    ax.tick_params(length=2, pad=1.5)
    ax.spines[:].set_visible(False)
    if labelled:
        ax.set_ylabel("Distance from centre (µm)", labelpad=1)
    else:
        ax.set_yticklabels([])


def figure_1(table, results, movie_dir):
    rows = {row.cell: row for row in table.itertuples()}
    cell = rows[ENDO_EXAMPLE]
    colour, um = COLOUR[cell.cell_type], cell.um_per_px
    angle, radius, included = read_table(results / "registered", cell.cell)
    late = f"{LATE_FRAME * SECONDS_PER_FRAME} s"

    fig = plt.figure(figsize=(WIDTH, 5.9))
    grid_a = fig.add_gridspec(1, 4, left=0.01, right=0.99, top=0.965, bottom=0.705, wspace=0.05)
    grid_bc = fig.add_gridspec(1, 2, left=0.055, right=0.47, top=0.635, bottom=0.4, wspace=0.06)
    grid_de = fig.add_gridspec(1, 2, left=0.60, right=0.985, top=0.635, bottom=0.4, wspace=0.2)
    grid_fg = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.31, bottom=0.07, wspace=0.24)

    # A: both reporters in one cell of each fate
    window = 500
    images = [(ENDO_EXAMPLE, "mrfp", "Endoderm: mRFP"), (ENDO_EXAMPLE, "gfp", "Endoderm: $\\mathcal{sox17}$:GFP"),
              (MESO_EXAMPLE, "mrfp", "Mesoderm: mRFP"), (MESO_EXAMPLE, "gfp", "Mesoderm: $\\mathcal{gsc}$:GFP-CAAX")]
    for j, (name, channel, title) in enumerate(images):
        ax = fig.add_subplot(grid_a[0, j])
        ax.imshow(stretch(read_frames(movie_dir, rows[name], channel, [0], window)[0]), cmap="gray", vmin=0, vmax=1)
        hide_axes(ax)
        scale_bar(ax, window, window, rows[name].um_per_px)
        ax.set_title(title, color=COLOUR[rows[name].cell_type])
        if j == 0:
            panel_letter(ax, "A")

    # B, C: first and late frame overlaid, before and after registration
    for j, (folder, title) in enumerate((("unregistered", f"Raw crop, 0 s and {late}"), ("registered", "After StackReg"))):
        ax = fig.add_subplot(grid_bc[0, j])
        stack = tifffile.imread(results / folder / f"{cell.cell}.tif")
        first, second = (stretch(stack[f], (5, 99.8), 1.5) for f in (0, LATE_FRAME))
        ax.imshow(np.dstack([first, second, first]))
        hide_axes(ax)
        scale_bar(ax, stack.shape[2], stack.shape[1], um)
        ax.set_title(title)
        if j == 0:
            ax.text(0.03, 0.97, "0 s", color="#ff66ff", fontsize=6.5, va="top", transform=ax.transAxes)
            ax.text(0.03, 0.89, late, color="#55ff55", fontsize=6.5, va="top", transform=ax.transAxes)
        else:
            ax.plot(cell.centre_x, cell.centre_y, "+", color="w", ms=6, mew=1)
        panel_letter(ax, "BC"[j])

    # D, E: thresholded edge, then the edge moved onto the membrane
    _, threshold, _ = read_table(results / "registered", cell.cell, edge="threshold")
    shown = int(25 / um)                           # 0 to 25 um from the centre
    extent = (0, 360, 0, shown * um)
    ax = fig.add_subplot(grid_de[0, 0])
    edges = tifffile.imread(results / "registered" / f"{cell.cell}_edges.tif")[LATE_FRAME]
    ax.imshow(edges[:shown] > 0, cmap="gray", origin="lower", aspect="auto", extent=extent, interpolation="nearest")
    ax.set_title("Li threshold + Find Edges")
    polar_axes(ax, True)
    panel_letter(ax, "D", -0.075)
    ax = fig.add_subplot(grid_de[0, 1])
    polar = tifffile.imread(results / "registered" / f"{cell.cell}_polar.tif")[LATE_FRAME]
    ax.imshow(stretch(polar[:, :shown].T, sigma=0.8), cmap="gray", origin="lower", aspect="auto", extent=extent)
    ax.plot(angle, threshold[:, LATE_FRAME] * um, color=AMBER, lw=0.7, ls=(0, (4, 2)))
    ax.plot(angle, radius[:, LATE_FRAME] * um, color=CYAN, lw=0.9)
    ax.text(0.97, 0.96, "threshold", color=AMBER, fontsize=6.3, ha="right", va="top", transform=ax.transAxes)
    ax.text(0.97, 0.87, "membrane", color=CYAN, fontsize=6.3, ha="right", va="top", transform=ax.transAxes)
    ax.set_title(f"Polar transform, {late}")
    polar_axes(ax, False)
    panel_letter(ax, "E", -0.02)

    # F, G: normalised radius over time and its SD at each angle
    normalised = radius / np.nanmean(radius[included])
    ax = fig.add_subplot(grid_fg[0, 0])
    for f in range(N_FRAMES):
        ax.plot(angle, normalised[:, f], color=time_colour(f), lw=0.5)
    angle_axis(ax)
    ax.set_ylabel("Normalised radius")
    ax.set_ylim(np.nanmin(normalised) - 0.03, np.nanmax(normalised) + 0.17)
    ax.set_title(f"Membrane radius in all {N_FRAMES} frames")
    bar = time_bar(fig, ax.inset_axes([0.68, 0.9, 0.28, 0.05]), [0, LAST_SECOND])
    bar.ax.tick_params(labelsize=6, width=0.5, length=1.5, pad=1)
    ax.text(0.66, 0.925, "Time (s)", fontsize=6, ha="right", va="center", transform=ax.transAxes)
    panel_letter(ax, "F", -0.075)
    ax = fig.add_subplot(grid_fg[0, 1])
    sd = np.nanstd(normalised, axis=1, ddof=1)
    ax.fill_between(angle, 0, sd, color=colour, alpha=0.25, lw=0)
    ax.plot(angle, sd, color=colour, lw=0.8)
    ax.axhline(cell.index, color="k", ls="--", lw=0.7)
    ax.text(0.98, 0.96, f"dashed line: mean = fluctuation index = {cell.index:.3f}", ha="right", va="top",
            fontsize=6.3, transform=ax.transAxes)
    ax.set_ylim(0, sd.max() * 1.18)
    angle_axis(ax)
    ax.set_ylabel("SD over time")
    ax.set_title("SD of the normalised radius at each angle")
    panel_letter(ax, "G", -0.075)
    save(fig, results, "Fig1_workflow")


# ---------- Figure 2: blebs and outlines ----------
def figure_2(table, results, movie_dir):
    main = table[table.in_main_analysis]
    fig = plt.figure(figsize=(WIDTH, 6.0))
    strips = fig.add_gridspec(2, 6, left=0.035, right=0.995, top=0.955, bottom=0.615, wspace=0.03, hspace=0.04)
    outlines = fig.add_gridspec(3, 5, left=0.035, right=0.995, top=0.56, bottom=0.065, wspace=0.02, hspace=0.06)
    fig.text(0, 0.975, "A", fontsize=9, fontweight="bold", va="center")
    fig.text(0, 0.575, "B", fontsize=9, fontweight="bold", va="center")

    # A: one cell of each fate over time
    frames, window = [0, 6, 12, 18, 24, 29], 520
    for i, name in enumerate((ENDO_EXAMPLE, MESO_EXAMPLE)):
        cell = next(table[table.cell == name].itertuples())
        images = [ndi.gaussian_filter(im.astype(float), 1) for im in read_frames(movie_dir, cell, "mrfp", frames, window)]
        low, high = np.percentile(images[0], [2, 99.8])
        for j, image in enumerate(images):
            ax = fig.add_subplot(strips[i, j])
            ax.imshow(image, cmap="gray", vmin=low, vmax=high)
            hide_axes(ax)
            if i == 0:
                ax.set_title(f"{frames[j] * SECONDS_PER_FRAME} s")
            if j == 0:
                ax.set_ylabel(cell.cell_type.capitalize(), color=COLOUR[cell.cell_type], fontsize=7.5,
                              fontweight="bold", labelpad=3)
        scale_bar(ax, window, window, cell.um_per_px)

    # B: all 30 outlines of every cell, highest index first
    curves = {}
    for cell in main.itertuples():
        angle, radius, included = read_table(results / "registered", cell.cell)
        r = np.where(included[:, None], radius * cell.um_per_px, np.nan)
        theta = np.radians(angle)[:, None]
        curves[cell.cell] = [v - (np.nanmin(v) + np.nanmax(v)) / 2 for v in (r * np.cos(theta), -r * np.sin(theta))]
    half = max(np.nanmax(y) for _, y in curves.values()) + 0.5
    ordered = main.sort_values(["cell_type", "index"], ascending=[True, False])
    for k, cell in enumerate(ordered.itertuples()):
        ax = fig.add_subplot(outlines[k // 5, k % 5])
        hide_axes(ax)
        x, y = curves[cell.cell]
        for f in range(N_FRAMES):
            ax.plot(np.append(x[:, f], x[0, f]), np.append(y[:, f], y[0, f]), color=time_colour(f), lw=0.4)
        ax.text(0, 0, f"{cell.index:.3f}", color=COLOUR[cell.cell_type], fontsize=7.5, fontweight="bold",
                ha="center", va="center")
        ax.set_xlim(-1.25 * half, 1.25 * half)
        ax.set_ylim(-half, half)
        ax.set_aspect("equal")
    ax.plot([1.2 * half - 10, 1.2 * half], [1 - half, 1 - half], color="k", lw=1.4, clip_on=False, solid_capstyle="butt")
    ax.text(1.2 * half - 5, 2 - half, "10 µm", ha="center", va="bottom", fontsize=6.3)
    for fate, y in zip(FATES, (0.56 - 0.495 / 6, 0.065 + 0.495 / 3)):
        fig.text(0.012, y, f"{fate.capitalize()} (n = {sum(main.cell_type == fate)})", color=COLOUR[fate], fontsize=7.5,
                 fontweight="bold", rotation=90, va="center", ha="center")
    bar = time_bar(fig, fig.add_axes([0.4, 0.034, 0.25, 0.012]), [0, 100, 200, LAST_SECOND])
    bar.ax.tick_params(labelsize=6, width=0.5, length=2, pad=1)
    fig.text(0.39, 0.04, "Time (s)", ha="right", va="center", fontsize=6.5)
    save(fig, results, "Fig2_blebs")


# ---------- Figure 3: quantification ----------
def p_text(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.2f}"


def figure_3(table, results):
    main = table[table.in_main_analysis]
    groups = {fate: main[main.cell_type == fate] for fate in FATES}
    comparisons = analyses(table)
    fig = plt.figure(figsize=(WIDTH, 3.25))
    left = fig.add_gridspec(1, 1, left=0.085, right=0.46, top=0.93, bottom=0.14)
    right = fig.add_gridspec(1, 1, left=0.695, right=0.985, top=0.9, bottom=0.2)

    # A: index of every cell
    ax = fig.add_subplot(left[0])
    jitter = np.random.default_rng(4)
    for i, (fate, group) in enumerate(groups.items()):
        group = group.sort_values("index")
        sides = np.where(np.arange(len(group)) % 2, 0.1, -0.1)
        xs = i + sides + jitter.uniform(-0.03, 0.03, len(group))
        for x, cell in zip(xs, group.itertuples()):
            ax.scatter(x, cell.index, s=34, marker=MARKER[cell.movie], color=COLOUR[fate], edgecolor="white", lw=0.5, zorder=3)
        ax.errorbar(i + 0.33, group["index"].mean(), yerr=stats.sem(group["index"]), fmt="_", color="k", ms=14, mew=1.4,
                    elinewidth=1.1, capsize=3.5, zorder=4)
    top = main["index"].max() * 1.08
    ax.plot([0, 0, 1, 1], [top - 0.002, top, top, top - 0.002], color="k", lw=0.7)
    ax.text(0.5, top + 0.0015, p_text(comparisons["Main analysis"]["p"]), ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks([0, 1], [f"{fate.capitalize()} (n = {len(group)})" for fate, group in groups.items()], fontsize=7.5)
    ax.set_xlim(-0.4, 1.55)
    ax.set_ylim(0, top * 1.1)
    ax.set_ylabel("Fluctuation index", fontsize=7.5)
    panel_letter(ax, "A", -0.08, 0.035)

    # B: difference between the fates in every version of the analysis
    ax = fig.add_subplot(right[0])
    ax.axvline(0, color="k", lw=0.6, ls="--")
    mouse = 100 * MOUSE_EXCESS
    ax.axvline(mouse, color=GREY, lw=0.7, ls=":")
    ax.text(mouse, 1.01, f"mouse, +{mouse:.0f}%", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.2, color=GREY)
    labels = []
    for k, (name, c) in enumerate(comparisons.items()):
        centre, low, high = (100 * c[key] / c["meso"].mean() for key in ("difference", "low", "high"))
        style = dict(fmt="o", color="#666", ms=4, elinewidth=0.9) if k else dict(fmt="D", color="k", ms=5, elinewidth=1.3)
        ax.errorbar(centre, -k, xerr=[[centre - low], [high - centre]], capsize=2.5, **style)
        ax.text(1.0, -k, p_text(c["p"]), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.3)
        labels.append(f"{name}\n({len(c['endo'])} endoderm, {len(c['meso'])} mesoderm)")
    ax.set_yticks(-np.arange(len(labels)), labels)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_ylim(0.5 - len(labels), 0.55)
    ax.set_xlim(-65, 88)
    ax.set_xticks([-50, -25, 0, 25, 50])
    ax.set_xlabel("Difference between means (% of mesoderm)", labelpad=1)
    ax.text(0.5, -0.19, "← mesoderm higher      endoderm higher →", transform=ax.transAxes, ha="center", va="top",
            fontsize=6.2, color=GREY)
    panel_letter(ax, "B", -0.235, 0.065)
    save(fig, results, "Fig3_quantification")


# ---------- Figure S1: both edges on every cell ----------
def figure_s1(table, results):
    fig, axes = plt.subplots(3, 6, figsize=(WIDTH, 3.55))
    fig.subplots_adjust(left=0.005, right=0.995, top=0.955, bottom=0.005, wspace=0.04, hspace=0.14)
    half = 250                                     # half the side of each image, px
    for ax, cell in zip(axes.flat, table.itertuples()):
        image = tifffile.imread(results / "registered" / f"{cell.cell}.tif")[LATE_FRAME]
        ax.imshow(stretch(image, (1, 99.7)), cmap="gray", vmin=0, vmax=1)
        for edge, colour, style in (("threshold", AMBER, (0, (4, 2))), ("membrane", CYAN, "-")):
            angle, radius, included = read_table(results / "registered", cell.cell, edge)
            r = np.where(included, radius[:, LATE_FRAME], np.nan)
            theta = np.radians(angle)
            x, y = cell.centre_x + r * np.cos(theta), cell.centre_y + r * np.sin(theta)
            ax.plot(np.append(x, x[0]), np.append(y, y[0]), color=colour, lw=0.7, ls=style)
        ax.set_facecolor("k")
        hide_axes(ax)
        ax.set_xlim(cell.centre_x - half, cell.centre_x + half)
        ax.set_ylim(cell.centre_y + half, cell.centre_y - half)
        label = cell.cell.replace("cell", "C") + ("" if cell.in_main_analysis else " (left out)")
        ax.set_title(label, color=COLOUR[cell.cell_type], pad=2)
    length = 10 / cell.um_per_px
    ax.add_patch(Rectangle((cell.centre_x + 0.9 * half - length, cell.centre_y + 0.84 * half), length, 10, color="w", lw=0))
    key = axes.flat[-1]
    key.axis("off")
    for y, colour, style, text in ((0.66, "#d99000", (0, (4, 2)), "threshold edge"), (0.48, "#00a8bd", "-", "membrane edge")):
        key.plot([0.08, 0.28], [y, y], color=colour, lw=1.2, ls=style, transform=key.transAxes)
        key.text(0.34, y, text, fontsize=6.5, va="center", transform=key.transAxes)
    save(fig, results, "FigS1_edges")


def main(results, movie_dir):
    table = load(results)
    figure_1(table, results, movie_dir)
    figure_2(table, results, movie_dir)
    figure_3(table, results)
    figure_s1(table, results)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
