"""Robustness check: fluctuation index from an edge drawn at half-maximum intensity.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python half_max_edge.py RESULTS
Reads the registered polar stacks and writes RESULTS/half_max_edge.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

from common import cells, fluctuation_index, read_table


def half_max_radius(polar, radius):
    """Outermost pixel at or above half-maximum, per angle and frame.

    polar: frame x angle x distance. radius: threshold-edge radius, angle x frame,
    used only to decide where the background and the cell are.
    """
    polar = ndi.gaussian_filter(polar.astype(float), (0, 1, 2))
    n_frames, n_angles, n_dist = polar.shape
    out = np.full((n_angles, n_frames), np.nan)
    for f, image in enumerate(polar):
        mean_radius = np.nanmean(radius[:, f])
        background = np.median(image[:, int(min(1.4 * mean_radius, n_dist - 20)):])
        top = np.percentile(image[:, :int(1.2 * mean_radius)], 99.5)
        above = image >= background + 0.5 * (top - background)
        limit = int(min(1.6 * mean_radius, n_dist))
        for a in range(n_angles):
            hits = np.nonzero(above[a, :limit])[0]
            if len(hits):
                out[a, f] = hits.max()
    return out


def main(results):
    folder = results / "registered"
    rows = []
    for cell in cells.itertuples():
        _, radius, included = read_table(folder, cell.cell)
        edge = half_max_radius(tifffile.imread(folder / f"{cell.cell}_polar.tif"), radius)
        rows.append({
            "cell": cell.cell,
            "index_half_max_edge": fluctuation_index(edge, included),
            "offset_um": np.nanmean(radius[included] - edge[included]) * cell.um_per_px,
        })
    table = pd.DataFrame(rows)
    table.to_csv(results / "half_max_edge.csv", index=False)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
