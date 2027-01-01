"""Cell-selection check: GFP and mRFP levels, and a strip of frames for every cell.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python marker_montage.py RESULTS MOVIES
Writes RESULTS/marker_levels.csv and RESULTS/bleb_montage_1.png to _3.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import ndimage as ndi

from common import SECONDS_PER_FRAME, cells, read_frames, read_table

FRAMES = [0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 29]


def level(image, inside, outside):
    """Median signal inside the cell above background, and the background."""
    background = np.median(image[outside])
    return np.median(image[inside]) - background, background


def main(results, movie_dir):
    rows, strips = [], []
    for cell in cells.itertuples():
        _, radius, included = read_table(results / "unregistered", cell.cell, edge="threshold")
        mean_radius = np.nanmean(radius[included])
        mrfp = [im.astype(float) for im in read_frames(movie_dir, cell, "mrfp", FRAMES)]
        gfp = read_frames(movie_dir, cell, "gfp", [0])[0].astype(float)
        yy, xx = np.mgrid[:cell.crop_h, :cell.crop_w]
        distance = np.hypot(xx - cell.centre_x, yy - cell.centre_y)
        inside, outside = distance < 0.5 * mean_radius, distance > 1.35 * mean_radius
        gfp_signal, gfp_background = level(gfp, inside, outside)
        mrfp_signal, mrfp_background = level(mrfp[0], inside, outside)
        rows.append({
            "cell": cell.cell, "cell_type": cell.cell_type, "movie": cell.movie,
            "gfp_above_background": gfp_signal, "gfp_background": gfp_background,
            "mrfp_above_background": mrfp_signal, "mrfp_background": mrfp_background,
        })
        strips.append((cell, [ndi.gaussian_filter(im, 1.2) for im in mrfp], ndi.gaussian_filter(gfp, 1.5)))
    table = pd.DataFrame(rows)
    table.to_csv(results / "marker_levels.csv", index=False)
    print(table.round(1).to_string(index=False))

    for part in range(3):
        group = strips[6 * part:6 * part + 6]
        fig, axes = plt.subplots(len(group), len(FRAMES) + 1, figsize=(24, 2.15 * len(group)))
        for row, (cell, mrfp, gfp) in zip(axes, group):
            low, high = np.percentile(mrfp[0], [2, 99.7])
            for ax, frame, image in zip(row, FRAMES, mrfp):
                ax.imshow(image, cmap="gray", vmin=low, vmax=high)
                ax.set_title(f"{cell.cell} {frame * SECONDS_PER_FRAME} s", fontsize=9)
            row[-1].imshow(gfp, cmap="gray", vmin=np.percentile(gfp, 1), vmax=np.percentile(gfp, 99.8))
            row[-1].set_title(f"{cell.cell} GFP, 0 s", fontsize=9)
        for ax in axes.flat:
            ax.axis("off")
        fig.tight_layout(pad=0.3)
        fig.savefig(results / f"bleb_montage_{part + 1}.png", dpi=62)
        plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
