# Membrane fluctuation of dissociated zebrafish progenitors

Analysis code for an MD3A1 lab report comparing membrane surface fluctuation in endoderm and mesoderm progenitor cells.

Each cell is cropped from a 5 min movie (30 frames, one every 10 s), registered to its first frame, unwrapped into polar coordinates and outlined by a Li threshold. That outline follows the out-of-focus glow, so it is then moved onto the membrane. The **fluctuation index** is the standard deviation over time of the normalised membrane radius, averaged over all angles.

## Files

| File | What it does |
|---|---|
| `cells.csv` | Crop, centre, neighbours to blank and angles to exclude for each of the 17 cells, why two were left out of the main analysis, and which cells had a bleb that travelled round them |
| `movies.csv` | File name, channels and pixel size of each movie |
| `Analyse_Cell.ijm` | Fiji macro: from the raw movie to the thresholded edge at 360 angles in 30 frames, for one cell |
| `run_all_cells.ijm` | Runs `Analyse_Cell.ijm` on every cell, with and without registration |
| `common.py` | Shared tables, paths and the definition of the fluctuation index |
| `membrane_edge.py` | Moves the thresholded edge inwards onto the membrane; this outline gives the index in the report |
| `recentred_index.py` | Check: index after removing whole-cell translation without StackReg; kymographs |
| `marker_montage.py` | Check: GFP and mRFP levels and frame montages used for cell selection |
| `compare_fates.py` | Statistics quoted in the report |
| `make_figures.py` | Figures 1–3 and S1 |

## How to run

Needs [Fiji](https://fiji.sc) (ImageJ 1.54p) with the StackReg, TurboReg and Polar Transformer plugins, and Python 3.12.

1. Put the movies listed in `movies.csv` in one folder.
2. In Fiji, choose *Plugins > Macros > Run...*, open `run_all_cells.ijm`, then pick the movie folder and a results folder.
3. Run the Python scripts:

```bash
pip install -r requirements.txt
python membrane_edge.py RESULTS
python recentred_index.py RESULTS
python marker_montage.py RESULTS MOVIES
python compare_fates.py RESULTS
python make_figures.py RESULTS MOVIES
```

The movies are not included: some were recorded by other groups in the practical.

## AI use

All of this code was written by Claude (Anthropic) to the author's instructions, which the module guidance classes as Level 4 (AI task completion with human evaluation). How the output was checked:

| Code | Check |
|---|---|
| `Analyse_Cell.ijm` | Detected edge drawn back onto the raw frames for every cell; radius and centre tested on a synthetic ring of known size |
| `run_all_cells.ijm` | Run again from the raw movies; all 17 threshold-edge indices matched the earlier run, with and without registration |
| `membrane_edge.py` | Outline drawn on every cell (Figure S1); index compared with the threshold edge cell by cell, and with search distances of 4 and 6 µm |
| `compare_fates.py` | Recomputes every threshold-edge index from the radius tables and stops if it differs from the macro |
| `recentred_index.py` | Independent of StackReg; compared cell by cell with the main index |
| `marker_montage.py` | Marker levels compared with the raw images |
| `make_figures.py` | Takes every number from the tables above; scale bars use the pixel size in the movie metadata |
