"""Figures 1-3 of the report.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python make_figures.py RESULTS MOVIES
Run half_max_edge.py and recentred_index.py first.
Writes Fig1_workflow, Fig2_blebs and Fig3_quantification (.pdf and .png) to RESULTS.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from scipy import ndimage as ndi, stats

from common import N_FRAMES, SECONDS_PER_FRAME, read_frames, read_table
from compare_fates import analyses, load

ENDO_EXAMPLE, MESO_EXAMPLE = "cell12", "cell11"
LATE_FRAME = 24                                    # frame compared with frame 0 in Figure 1
LAST_SECOND = (N_FRAMES - 1) * SECONDS_PER_FRAME
WIDTH = 6.3                                        # figure width, inches
FATES = ("endoderm", "mesoderm")
COLOUR = {"endoderm": "#0072B2", "mesoderm": "#D55E00"}       # colour-blind safe
MARKER = {"image_2": "s", "Embryos 2": "^", "Embryos 3": "o", "Embryo 5": "D", "DSMO_12": "o", "DSMO_10": "D"}
AMBER, GREY = "#ffb000", "#555"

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
def design_panel(ax, n_all, n_endo, n_meso):
    ax.axis("off")
    ax.set_xlim(0, 112)
    ax.set_ylim(0, 30)
    boxes = [                                      # left edge, width, heading, text
        (3.2, 29, "Injection at the 1-cell stage",
         "Endoderm: Tg($\\mathcal{sox17}$:GFP)\n+ 100 pg $\\mathcal{sox32}$ mRNA + mRFP\n"
         "Mesoderm: Tg($\\mathcal{gsc}$:GFP-CAAX)\n+ 100 pg $\\mathcal{cyc}$ mRNA\n"
         "+ 2 ng $\\mathcal{sox32}$ MO + mRFP"),
        (35.3, 19, "Dissociation", "10–15 embryos pipetted\nto single cells, washed\n3× in DMEM/F12"),
        (57.4, 14.5, "Plating", "Poly-L-lysine-\ncoated glass-\nbottom dish"),
        (74.3, 19, "Live imaging", "Mid-plane of each cell,\nmRFP + GFP, every 10 s\nfor 5 min (30 frames)"),
        (95.6, 15.5, "Cell selection", f"{n_all} cells analysed;\n{n_endo + n_meso} in the main\n"
                                       f"analysis ({n_endo} endoderm,\n{n_meso} mesoderm)"),
    ]
    for x, width, heading, text in boxes:
        ax.add_patch(FancyBboxPatch((x, 1.5), width, 26, boxstyle="round,pad=0.4,rounding_size=1.2",
                                    fc="#f2f2f2", ec="#888", lw=0.6))
        ax.text(x + width / 2, 24, heading, ha="center", va="center", fontsize=7, fontweight="bold")
        ax.text(x + width / 2, 11, text, ha="center", va="center", fontsize=6.1, linespacing=1.25)
    for x in (32.75, 54.85, 72.2, 93.65):
        ax.add_patch(FancyArrowPatch((x, 14), (x + 2.1, 14), arrowstyle="-|>", mutation_scale=7, color=GREY, lw=0.8))
    ax.text(0, 29, "A", fontsize=9, fontweight="bold", va="center")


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

    fig = plt.figure(figsize=(WIDTH, 6.95))
    grid_a = fig.add_gridspec(1, 1, left=0.01, right=0.99, top=0.985, bottom=0.845)
    grid_b = fig.add_gridspec(1, 4, left=0.01, right=0.99, top=0.795, bottom=0.575, wspace=0.05)
    grid_cd = fig.add_gridspec(1, 2, left=0.055, right=0.47, top=0.525, bottom=0.325, wspace=0.06)
    grid_ef = fig.add_gridspec(1, 2, left=0.60, right=0.99, top=0.525, bottom=0.325, wspace=0.12)
    grid_gh = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.255, bottom=0.055, wspace=0.24)

    main = table[table.in_main_analysis]
    design_panel(fig.add_subplot(grid_a[0]), len(table), *(sum(main.cell_type == fate) for fate in FATES))

    # B: both reporters in one cell of each fate
    window = 500
    images = [(ENDO_EXAMPLE, "mrfp", "Endoderm: mRFP"), (ENDO_EXAMPLE, "gfp", "Endoderm: $\\mathcal{sox17}$:GFP"),
              (MESO_EXAMPLE, "mrfp", "Mesoderm: mRFP"), (MESO_EXAMPLE, "gfp", "Mesoderm: $\\mathcal{gsc}$:GFP-CAAX")]
    for j, (name, channel, title) in enumerate(images):
        ax = fig.add_subplot(grid_b[0, j])
        ax.imshow(stretch(read_frames(movie_dir, rows[name], channel, [0], window)[0]), cmap="gray", vmin=0, vmax=1)
        hide_axes(ax)
        scale_bar(ax, window, window, rows[name].um_per_px)
        ax.set_title(title, color=COLOUR[rows[name].cell_type])
        if j == 0:
            panel_letter(ax, "B")

    # C, D: first and late frame overlaid, before and after registration
    for j, (folder, title) in enumerate((("unregistered", f"Raw crop, 0 s and {late}"), ("registered", "After StackReg"))):
        ax = fig.add_subplot(grid_cd[0, j])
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
        panel_letter(ax, "CD"[j])

    # E, F: polar transform and detected edge
    shown = int(25 / um)                           # 0 to 25 um from the centre
    extent = (0, 360, 0, shown * um)
    ax = fig.add_subplot(grid_ef[0, 0])
    polar = tifffile.imread(results / "registered" / f"{cell.cell}_polar.tif")[LATE_FRAME]
    ax.imshow(stretch(polar[:, :shown].T, sigma=0.8), cmap="gray", origin="lower", aspect="auto", extent=extent)
    ax.plot(angle, radius[:, LATE_FRAME] * um, color=AMBER, lw=0.8)
    ax.text(0.98, 0.95, "detected edge", color=AMBER, fontsize=6.5, ha="right", va="top", transform=ax.transAxes)
    ax.set_title(f"Polar transform, {late}")
    polar_axes(ax, True)
    panel_letter(ax, "E", -0.075)
    ax = fig.add_subplot(grid_ef[0, 1])
    edges = tifffile.imread(results / "registered" / f"{cell.cell}_edges.tif")[LATE_FRAME]
    ax.imshow(edges[:shown] > 0, cmap="gray", origin="lower", aspect="auto", extent=extent, interpolation="nearest")
    ax.set_title("Threshold (Li) + Find Edges")
    polar_axes(ax, False)
    panel_letter(ax, "F", -0.02)

    # G, H: normalised radius over time and its SD at each angle
    normalised = radius / np.nanmean(radius[included])
    ax = fig.add_subplot(grid_gh[0, 0])
    for f in range(N_FRAMES):
        ax.plot(angle, normalised[:, f], color=time_colour(f), lw=0.5)
    angle_axis(ax)
    ax.set_ylabel("Normalised radius")
    ax.set_ylim(normalised.min() - 0.03, normalised.max() + 0.17)
    ax.set_title(f"Radius in all {N_FRAMES} frames")
    bar = time_bar(fig, ax.inset_axes([0.68, 0.9, 0.28, 0.05]), [0, LAST_SECOND])
    bar.ax.tick_params(labelsize=6, width=0.5, length=1.5, pad=1)
    ax.text(0.66, 0.925, "Time (s)", fontsize=6, ha="right", va="center", transform=ax.transAxes)
    panel_letter(ax, "G", -0.075)
    ax = fig.add_subplot(grid_gh[0, 1])
    sd = normalised.std(axis=1, ddof=1)
    ax.fill_between(angle, 0, sd, color=colour, alpha=0.25, lw=0)
    ax.plot(angle, sd, color=colour, lw=0.8)
    ax.axhline(cell.index, color="k", ls="--", lw=0.7)
    ax.text(0.98, 0.96, f"dashed line: mean = fluctuation index = {cell.index:.3f}", ha="right", va="top",
            fontsize=6.3, transform=ax.transAxes)
    ax.set_ylim(0, sd.max() * 1.18)
    angle_axis(ax)
    ax.set_ylabel("SD over time")
    ax.set_title("SD of the normalised radius at each angle")
    panel_letter(ax, "H", -0.075)
    save(fig, results, "Fig1_workflow")


# ---------- Figure 2: blebs and outlines ----------
def figure_2(table, results, movie_dir):
    main = table[table.in_main_analysis]
    fig = plt.figure(figsize=(WIDTH, 6.0))
    strips = fig.add_gridspec(2, 6, left=0.035, right=0.995, top=0.955, bottom=0.615, wspace=0.03, hspace=0.04)
    outlines = fig.add_gridspec(3, 5, left=0.035, right=0.995, top=0.545, bottom=0.06, wspace=0.02, hspace=0.2)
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
        curves[cell.cell] = r * np.cos(theta), -r * np.sin(theta)
    half = np.ceil(max(np.nanmax(np.abs(y)) for _, y in curves.values())) + 1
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
    for fate, y in zip(FATES, (0.545 - 0.485 / 6, 0.06 + 0.485 / 3)):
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
    fig = plt.figure(figsize=(WIDTH, 4.95))
    top = fig.add_gridspec(1, 3, left=0.085, right=0.98, top=0.945, bottom=0.6, wspace=0.42, width_ratios=[1.15, 1, 1])
    bottom = fig.add_gridspec(1, 2, left=0.235, right=0.98, top=0.44, bottom=0.135, wspace=0.36, width_ratios=[1.55, 1])

    # A: index of every cell
    ax = fig.add_subplot(top[0])
    jitter = np.random.default_rng(4)
    for i, (fate, group) in enumerate(groups.items()):
        group = group.sort_values("index")
        sides = np.where(np.arange(len(group)) % 2, 0.09, -0.09)
        xs = i + sides + jitter.uniform(-0.03, 0.03, len(group))
        for x, cell in zip(xs, group.itertuples()):
            ax.scatter(x, cell.index, s=17, marker=MARKER[cell.movie], color=COLOUR[fate], edgecolor="white", lw=0.4, zorder=3)
        ax.errorbar(i + 0.32, group["index"].mean(), yerr=stats.sem(group["index"]), fmt="_", color="k", ms=9, mew=1.1,
                    elinewidth=0.9, capsize=2.5, zorder=4)
    ax.plot([0, 1], [0.117, 0.117], color="k", lw=0.6)
    ax.text(0.5, 0.1185, p_text(comparisons["Main analysis"]["p"]), ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks([0, 1], [f"{fate.capitalize()}\n(n = {len(group)})" for fate, group in groups.items()])
    ax.set_xlim(-0.4, 1.55)
    ax.set_ylim(0, 0.13)
    ax.set_ylabel("Fluctuation index")
    panel_letter(ax, "A", -0.08, 0.025)

    # B: effect of registration
    ax = fig.add_subplot(top[1])
    pair = ["index_no_registration", "index"]
    offset = {"endoderm": -0.045, "mesoderm": 0.045}
    for fate, group in groups.items():
        x = np.array([0, 1]) + offset[fate]
        for values in group[pair].to_numpy():
            ax.plot(x, values, color=COLOUR[fate], lw=0.7, marker="o", ms=2.6, alpha=0.6)
        ax.plot(x, group[pair].mean(), color=COLOUR[fate], lw=2.2, marker="o", ms=4.5, mec="w", mew=0.5, zorder=5,
                label=f"{fate.capitalize()} mean")
    change = 100 * (main["index"] / main.index_no_registration - 1).mean()
    p = stats.wilcoxon(main["index"], main.index_no_registration).pvalue
    ax.text(0.5, 0.0355, f"−{abs(change):.0f}% on average,\n{p_text(p)}", ha="center", va="center", fontsize=6.3)
    ax.set_xticks([0, 1], ["No\nregistration", "StackReg"])
    ax.set_xlim(-0.2, 1.2)
    ax.set_ylim(0, 0.17)
    ax.set_ylabel("Fluctuation index")
    ax.legend(loc="lower left", borderaxespad=0.1, handlelength=1.4)
    panel_letter(ax, "B", -0.07, 0.025)

    # C: threshold edge against half-maximum edge
    ax = fig.add_subplot(top[2])
    for fate, group in groups.items():
        ax.scatter(group["index"], group.index_half_max_edge, s=13, color=COLOUR[fate], edgecolor="white", lw=0.4)
    r, p = stats.pearsonr(main["index"], main.index_half_max_edge)
    assert (main.index_half_max_edge > main["index"]).all()
    limits = [0.02, 0.02 * np.ceil(main[["index", "index_half_max_edge"]].to_numpy().max() / 0.02 + 0.2)]
    ticks = np.arange(0.04, limits[1] + 1e-9, 0.04)
    ax.plot(limits, limits, color="#888", lw=0.6, ls=":")
    ax.text(0.05, 0.96, f"r = {r:.2f}, {p_text(p)}", transform=ax.transAxes, ha="left", va="top", fontsize=6.5)
    ax.text(0.97, 0.06, f"all {len(main)} cells above\nthe line of equality", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=6.2, color=GREY)
    ax.set(xlim=limits, ylim=limits, xticks=ticks, yticks=ticks, xlabel="Index, threshold edge",
           ylabel="Index, half-maximum edge")
    panel_letter(ax, "C", -0.075, 0.025)

    # D: difference between the fates in every version of the analysis
    ax = fig.add_subplot(bottom[0])
    ax.axvline(0, color="k", lw=0.6, ls="--")
    labels = []
    for k, (name, c) in enumerate(comparisons.items()):
        centre, low, high = (100 * c[key] / c["meso"].mean() for key in ("difference", "low", "high"))
        style = dict(fmt="o", color="#666", ms=4, elinewidth=0.9) if k else dict(fmt="D", color="k", ms=4.5, elinewidth=1.2)
        ax.errorbar(centre, -k, xerr=[[centre - low], [high - centre]], capsize=2.5, **style)
        ax.text(1.0, -k, p_text(c["p"]), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5)
        labels.append(f"{name}\n({len(c['endo'])} endo, {len(c['meso'])} meso)")
    ax.set_yticks(-np.arange(len(labels)), labels)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_ylim(0.4 - len(labels), 0.6)
    ax.set_xlim(-60, 85)
    ax.set_xlabel("Endoderm − mesoderm (% of mesoderm mean)", labelpad=1)
    ax.text(0.5, -0.255, "← mesoderm higher          endoderm higher →", transform=ax.transAxes, ha="center", va="top",
            fontsize=6.2, color=GREY)
    panel_letter(ax, "D", -0.23, 0.025)

    # E: index against cell size
    ax = fig.add_subplot(bottom[1])
    for fate, group in groups.items():
        ax.scatter(group.mean_radius_um, group["index"], s=13, color=COLOUR[fate], edgecolor="white", lw=0.4,
                   label=fate.capitalize())
    r, p = stats.pearsonr(main.mean_radius_um, main["index"])
    ax.text(0.97, 0.97, f"r = {r:.2f}, {p_text(p)}".replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
    ax.set_xlabel("Mean detected radius (µm)")
    ax.set_ylabel("Fluctuation index")
    ax.set_ylim(0, 0.13)
    ax.legend(loc="lower left", handletextpad=0.1, borderaxespad=0.1)
    panel_letter(ax, "E", -0.08, 0.025)
    save(fig, results, "Fig3_quantification")


def main(results, movie_dir):
    table = load(results)
    figure_1(table, results, movie_dir)
    figure_2(table, results, movie_dir)
    figure_3(table, results)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
