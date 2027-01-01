"""Paths, tables and helpers shared by the analysis scripts.

AI use: written by Claude (Anthropic); see README.md.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

CODE = Path(__file__).resolve().parent
N_FRAMES = 30
SECONDS_PER_FRAME = 10

cells = pd.read_csv(CODE / "cells.csv", keep_default_na=False)
movies = pd.read_csv(CODE / "movies.csv").set_index("movie")
cells["um_per_px"] = cells.movie.map(movies.um_per_px)
cells["in_main_analysis"] = cells.left_out_because == "none"


def read_table(folder, cell, edge="membrane"):
    """Outline of one cell: angles, radius in px (angle x frame), included angles.

    edge: "membrane" (membrane_edge.py, the main measurement) or "threshold" (Analyse_Cell.ijm).
    """
    suffix = {"membrane": "membrane_edge", "threshold": "membrane_table"}[edge]
    table = pd.read_csv(Path(folder) / f"{cell}_{suffix}.csv")
    radius = table[[f"t{i}_px" for i in range(1, N_FRAMES + 1)]].to_numpy(float)
    return table.Angle.to_numpy(), radius, table.Included.to_numpy() == 1


def fluctuation_index(radius, included):
    """Mean over angles of the SD over time of radius / the cell's mean radius."""
    r = radius[included]
    return np.nanmean(np.nanstd(r / np.nanmean(r), axis=1, ddof=1))


def amplitude(radius, included):
    """Mean over angles of the SD over time of the radius itself, in px."""
    return np.nanmean(np.nanstd(radius[included], axis=1, ddof=1))


def read_frames(movie_dir, cell, channel, frames, window=None):
    """Crops of one cell from the raw movie. channel is 'mrfp' or 'gfp'.

    window: side in px of a square crop about the centre of the cell's box
    (default: the box itself).
    """
    movie = movies.loc[cell.movie]
    x, y, w, h = cell.crop_x, cell.crop_y, cell.crop_w, cell.crop_h
    with tifffile.TiffFile(Path(movie_dir) / movie.file) as tif:
        n_channels = tif.series[0].shape[1]
        height, width = tif.pages[0].shape
        if window:
            x = int(np.clip(x + w // 2 - window // 2, 0, width - window))
            y = int(np.clip(y + h // 2 - window // 2, 0, height - window))
            w = h = window
        c = movie[f"{channel}_channel"] - 1
        return [tif.pages[t * n_channels + c].asarray()[y:y + h, x:x + w] for t in frames]
