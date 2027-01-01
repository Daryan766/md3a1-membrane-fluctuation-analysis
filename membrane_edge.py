"""Move the threshold edge onto the membrane.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python membrane_edge.py RESULTS
The Li threshold follows the outer limit of the out-of-focus glow, 1-2 um outside the
membrane. At every angle and frame this script looks inwards from that edge, finds the
brightest point within SEARCH_UM (the membrane) and takes the outermost point that is
still at half its height above the background.
Reads the polar stacks and membrane tables, and writes <cell>_membrane_edge.csv next to them.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

from common import N_FRAMES, cells, read_table

SEARCH_UM = 5                       # how far inside the threshold edge to look for the membrane
SIGMA = 2                           # Gaussian blur over angle and distance, px
MEDIAN_HALF_WIDTH = 4               # median filter over angle, +/- degrees


def membrane_radius(polar, threshold_radius, um_per_px, search_um=SEARCH_UM):
    """Radius in px (angle x frame) from a polar stack (frame x angle x distance)."""
    smooth = ndi.gaussian_filter(polar.astype(float), (0, SIGMA, SIGMA), mode=("nearest", "wrap", "nearest"))
    n_frames, n_angles, n_distance = smooth.shape
    search = int(search_um / um_per_px)
    out = np.full((n_angles, n_frames), np.nan)
    for f, image in enumerate(smooth):
        outside = int(min(1.4 * np.nanmean(threshold_radius[:, f]), n_distance - 20))
        background = np.median(image[:, outside:])
        for a in range(n_angles):
            if np.isnan(threshold_radius[a, f]):
                continue
            edge = int(min(threshold_radius[a, f], n_distance - 1))
            start = max(edge - search, 2)
            profile = image[a, start:edge + 1]
            peak = int(profile.argmax())
            half_height = background + 0.5 * (profile[peak] - background)
            below = np.nonzero(profile[peak:] < half_height)[0]
            out[a, f] = start + peak + below[0] - 1 if len(below) else edge
    return median_over_angle(out)


def median_over_angle(radius):
    """Running median round the cell, to remove single-angle spikes."""
    k = MEDIAN_HALF_WIDTH
    wrapped = pd.DataFrame(np.concatenate([radius[-k:], radius, radius[:k]]))
    return wrapped.rolling(2 * k + 1, center=True, min_periods=3).median().to_numpy()[k:-k]


def main(results):
    for mode in ("registered", "unregistered"):
        folder = results / mode
        for cell in cells.itertuples():
            angle, threshold, included = read_table(folder, cell.cell, edge="threshold")
            polar = tifffile.imread(folder / f"{cell.cell}_polar.tif")
            radius = membrane_radius(polar, threshold, cell.um_per_px)
            table = pd.DataFrame(radius, columns=[f"t{i}_px" for i in range(1, N_FRAMES + 1)])
            table.insert(0, "Angle", angle)
            table.insert(1, "Included", included.astype(int))
            table.to_csv(folder / f"{cell.cell}_membrane_edge.csv", index=False)
            offset = np.nanmean((threshold - radius)[included]) * cell.um_per_px
            print(f"{mode} {cell.cell}: membrane {offset:.2f} um inside the threshold edge")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
