"""Endoderm against mesoderm: main comparison, robustness checks and power.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python compare_fates.py RESULTS
Run membrane_edge.py and recentred_index.py first.
Writes RESULTS/results_table.csv and RESULTS/stats.txt.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from common import SECONDS_PER_FRAME, amplitude, cells, fluctuation_index, read_table

MOUSE_EXCESS = 1.91 / 1.39 - 1      # primitive endoderm over epiblast precursors, Yanagida et al. 2022


def load(results):
    """One row per cell with every version of the index.

    "index" is the main measurement: registered movie, membrane edge. The threshold-edge
    index is recomputed here from each membrane table and must agree with the macro.
    """
    table = cells.copy()
    registered, unregistered = results / "registered", results / "unregistered"
    for folder, column in ((registered, "index_threshold"), (unregistered, "index_threshold_no_registration")):
        macro = pd.read_csv(folder / "fluctuation_index.csv").set_index("cell")["index"]
        table[column] = [fluctuation_index(*read_table(folder, c, "threshold")[1:]) for c in table.cell]
        assert np.allclose(table[column], table.cell.map(macro), atol=1e-5), f"{folder.name}: index does not match the macro"
    outlines = [read_table(registered, c)[1:] for c in table.cell]
    thresholds = [read_table(registered, c, "threshold")[1] for c in table.cell]
    table["index"] = [fluctuation_index(*outline) for outline in outlines]
    table["index_all_angles"] = [fluctuation_index(r, np.ones_like(included)) for r, included in outlines]
    table["index_no_registration"] = [fluctuation_index(*read_table(unregistered, c)[1:]) for c in table.cell]
    table["amplitude_um"] = [amplitude(*outline) for outline in outlines] * table.um_per_px
    table["mean_radius_um"] = [np.nanmean(r[included]) for r, included in outlines] * table.um_per_px
    table["threshold_offset_um"] = [np.nanmean((t - r)[included]) for t, (r, included) in zip(thresholds, outlines)] * table.um_per_px
    return table.merge(pd.read_csv(results / "recentred_index.csv"), on="cell", validate="one_to_one")


def by_fate(table, column):
    return (table.loc[table.cell_type == fate, column].to_numpy() for fate in ("endoderm", "mesoderm"))


def compare(table, column):
    """Welch's t-test, Mann-Whitney U and the difference (endoderm - mesoderm) with its 95% CI."""
    endo, meso = by_fate(table, column)
    n1, n2 = len(endo), len(meso)
    welch = stats.ttest_ind(endo, meso, equal_var=False)
    difference = endo.mean() - meso.mean()
    half_width = stats.t.ppf(0.975, welch.df) * np.sqrt(endo.var(ddof=1) / n1 + meso.var(ddof=1) / n2)
    pooled_sd = np.sqrt(((n1 - 1) * endo.var(ddof=1) + (n2 - 1) * meso.var(ddof=1)) / (n1 + n2 - 2))
    return {
        "endo": endo, "meso": meso, "t": welch.statistic, "df": welch.df, "p": welch.pvalue,
        "mann_whitney_p": stats.mannwhitneyu(endo, meso).pvalue,
        "difference": difference, "low": difference - half_width, "high": difference + half_width,
        "pooled_sd": pooled_sd,
    }


def analyses(table):
    """The main analysis and the four alternatives shown in Figure 3B."""
    main = table[table.in_main_analysis]
    return {
        "Main analysis": compare(main, "index"),
        "Threshold edge only": compare(main, "index_threshold"),
        "Re-centred, not rotated": compare(main, "index_recentred"),
        "All 17 cells": compare(table, "index"),
        "No travelling blebs": compare(main[main.travelling_bleb == "no"], "index"),
    }


def further_checks(table):
    """Checks reported only in the Supplementary Note."""
    main = table[table.in_main_analysis]
    return {
        "Amplitude in um, not divided by radius": compare(main, "amplitude_um"),
        "No registration": compare(main, "index_no_registration"),
        "All angles in every cell": compare(main, "index_all_angles"),
        "Cell 17 put back": compare(table[table.cell != "cell2"], "index"),
        "Cell 3 left out": compare(main[main.cell != "cell3"], "index"),
        "Cell 12 left out": compare(main[main.cell != "cell12"], "index"),
        "One value per movie (mean of its cells)": compare(main.groupby(["cell_type", "movie"], as_index=False)["index"].mean(), "index"),
    }


def power(difference, sd, n1, n2):
    """Power of a two-sided t-test with equal variances at alpha = 0.05."""
    df = n1 + n2 - 2
    shift = difference / (sd * np.sqrt(1 / n1 + 1 / n2))
    critical = stats.t.ppf(0.975, df)
    return 1 - stats.nct.cdf(critical, df, shift) + stats.nct.cdf(-critical, df, shift)


def half_time(radius, included):
    """Time for the radius at one angle to lose half its autocorrelation, in s."""
    r = radius[included]
    r = r / r.mean(axis=1, keepdims=True) - 1
    for lag in range(1, 15):
        if np.mean([np.corrcoef(row[:-lag], row[lag:])[0, 1] for row in r]) < 0.5:
            return lag * SECONDS_PER_FRAME
    return np.nan


def describe(name, r):
    """Group summaries and the comparison, as lines of text."""
    lines = [name]
    for fate, x in (("endoderm", r["endo"]), ("mesoderm", r["meso"])):
        lines.append(f"  {fate}: n={len(x)} mean={x.mean():.4f} SD={x.std(ddof=1):.4f} SEM={stats.sem(x):.4f} "
                     f"median={np.median(x):.4f} range={x.min():.4f}-{x.max():.4f}")
    percent = 100 / r["meso"].mean()
    lines.append(f"  difference={r['difference']:.4f} = {percent * r['difference']:.1f}% of the mesoderm mean "
                 f"[95% CI {percent * r['low']:.1f}, {percent * r['high']:.1f}]")
    lines.append(f"  Welch t={r['t']:.2f} df={r['df']:.1f} p={r['p']:.3f}; Mann-Whitney p={r['mann_whitney_p']:.3f}\n")
    return lines


def report(table, results):
    """All the numbers quoted in the text, as lines of text."""
    main = table[table.in_main_analysis]
    lines = []
    for name, r in {**analyses(table), **further_checks(table)}.items():
        lines += describe(name, r)

    r = analyses(table)["Main analysis"]
    n1, n2, sd, mesoderm = len(r["endo"]), len(r["meso"]), r["pooled_sd"], r["meso"].mean()
    detectable = optimize.brentq(lambda d: power(d, sd, n1, n2) - 0.8, 1e-4, 0.5)
    lines.append(f"Difference detectable with 80% power: {100 * detectable / mesoderm:.0f}% of the mesoderm mean")
    lines.append(f"Power for the {100 * MOUSE_EXCESS:.0f}% excess reported in mouse: {power(MOUSE_EXCESS * mesoderm, sd, n1, n2):.2f}")
    per_fate = next(n for n in range(3, 500) if power(0.2 * mesoderm, sd, n, n) >= 0.8)
    lines.append(f"Cells per fate needed to detect a 20% difference: {per_fate}")
    dropped = [compare(main[main.cell != c], "index")["p"] for c in main.cell]
    lines.append(f"Leaving out any one cell: p={min(dropped):.2f} to {max(dropped):.2f}")

    change = 100 * (main["index"] / main.index_no_registration - 1)
    lines.append(f"Effect of registration: {change.mean():.0f}% (range {change.min():.0f} to {change.max():.0f}), lower in "
                 f"{(change < 0).sum()} of {len(change)} cells")
    times = [half_time(*read_table(results / "registered", c)[1:]) for c in main.cell]
    lines.append(f"Autocorrelation half-time: {min(times):.0f}-{max(times):.0f} s, median {np.median(times):.0f} s")
    shift = main.centre_shift_um
    lines.append(f"Movement of the outline centre: mean {shift.mean():.1f} um ({shift.min():.1f}-{shift.max():.1f})")
    size = stats.pearsonr(main.mean_radius_um, main["index"])
    edge = stats.pearsonr(main["index"], main.index_threshold)
    lines.append(f"Mean radius: {main.mean_radius_um.mean():.1f} um ({main.mean_radius_um.min():.1f}-{main.mean_radius_um.max():.1f})")
    lines.append(f"Index against radius: r={size[0]:.2f} p={size[1]:.3f}")
    lines.append(f"Membrane edge against threshold edge: r={edge[0]:.2f} p={edge[1]:.1e}; the threshold edge lies "
                 f"{main.threshold_offset_um.mean():.2f} um further out ({main.threshold_offset_um.min():.1f}-"
                 f"{main.threshold_offset_um.max():.1f}) and gives a lower index in {(main['index'] > main.index_threshold).sum()} "
                 f"of {len(main)} cells ({100 * (main.index_threshold / main['index'] - 1).mean():.0f}% on average)")
    lines.append("\nMean index per movie")
    lines.append(main.groupby(["cell_type", "movie"])["index"].agg(["mean", "count"]).round(4).to_string())
    return "\n".join(lines) + "\n"


def main(results):
    table = load(results)
    columns = ["cell", "movie", "cell_type", "in_main_analysis", "index", "index_threshold", "index_recentred",
               "index_no_registration", "amplitude_um", "mean_radius_um", "threshold_offset_um", "centre_shift_um",
               "excluded_angles", "travelling_bleb"]
    table[columns].to_csv(results / "results_table.csv", index=False, float_format="%.4f")
    text = report(table, results)
    (results / "stats.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
