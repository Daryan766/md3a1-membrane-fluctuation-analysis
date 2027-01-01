"""Robustness check: remove whole-cell translation without StackReg.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python recentred_index.py RESULTS
Run membrane_edge.py first. Takes each unregistered outline, re-measures it from that frame's own centroid and
recomputes the fluctuation index. Also records how far the outline centre moved, and
draws a kymograph per cell: one bleb travelling round the cell is a diagonal band,
separate blebs are short patches.
Writes RESULTS/recentred_index.csv and RESULTS/kymographs.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import N_FRAMES, SECONDS_PER_FRAME, cells, fluctuation_index, read_table

DEGREES = np.arange(360)
THETA = np.radians(DEGREES)


def fill_gaps(radius, usable):
    """Interpolate over missing or excluded angles so they do not pull the centroid."""
    good = usable & ~np.isnan(radius)
    return np.interp(DEGREES, DEGREES[good], radius[good], period=360)


def centroid(radius):
    """Centroid of the polygon with the given radius at each degree."""
    x, y = radius * np.cos(THETA), radius * np.sin(THETA)
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    cross = x * y2 - x2 * y
    area = 3 * cross.sum()
    return ((x + x2) * cross).sum() / area, ((y + y2) * cross).sum() / area


def recentre(radius, cx, cy):
    """Outermost radius at each degree of the same outline, measured from (cx, cy)."""
    x, y = radius * np.cos(THETA) - cx, radius * np.sin(THETA) - cy
    fine = np.linspace(0, 360, 3601)
    x = np.interp(fine, np.arange(361), np.append(x, x[0]))
    y = np.interp(fine, np.arange(361), np.append(y, y[0]))
    angle = np.round(np.degrees(np.arctan2(y, x))).astype(int) % 360
    distance = np.hypot(x, y)
    out = np.full(360, np.nan)
    for a in DEGREES:
        if (angle == a).any():
            out[a] = distance[angle == a].max()
    return fill_gaps(out, np.ones(360, bool))


def main(results):
    rows = []
    fig, axes = plt.subplots(3, 6, figsize=(18, 11))
    for ax, cell in zip(axes.flat, cells.itertuples()):
        _, radius, included = read_table(results / "unregistered", cell.cell)
        outline = np.stack([fill_gaps(radius[:, f], included) for f in range(N_FRAMES)], axis=1)
        centres = np.array([centroid(outline[:, f]) for f in range(N_FRAMES)])
        moved = np.stack([recentre(outline[:, f], *centres[f]) for f in range(N_FRAMES)], axis=1)
        largest_shift = max(np.hypot(*(centres - c).T).max() for c in centres)
        rows.append({
            "cell": cell.cell,
            "index_recentred": fluctuation_index(moved, included),
            "centre_shift_um": largest_shift * cell.um_per_px,
        })
        ax.imshow((moved / moved.mean(axis=0)).T, aspect="auto", cmap="magma", vmin=0.8, vmax=1.35,
                  extent=(0, 360, N_FRAMES * SECONDS_PER_FRAME, 0))
        ax.set_title(f"{cell.cell} {cell.cell_type}")
        ax.set_xticks([0, 90, 180, 270, 360])
    axes.flat[-1].axis("off")
    fig.supxlabel("Angle (degrees)")
    fig.supylabel("Time (s)")
    fig.tight_layout()
    fig.savefig(results / "kymographs.png", dpi=60)

    table = pd.DataFrame(rows)
    table.to_csv(results / "recentred_index.csv", index=False)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
