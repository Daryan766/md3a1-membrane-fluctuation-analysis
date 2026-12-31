"""Endoderm against mesoderm: main comparison, robustness checks and power.

AI use: written by Claude (Anthropic); see README.md.

Usage:  python compare_fates.py RESULTS
Needs half_max_edge.csv and recentred_index.csv in RESULTS.
Writes RESULTS/results_table.csv and RESULTS/stats.txt.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

from common import SECONDS_PER_FRAME, cells, fluctuation_index, read_table

MOUSE_EXCESS = 1.91 / 1.39 - 1      # primitive endoderm over epiblast precursors, Yanagida et al. 2022


def load(results):
    """One row per cell with every version of the index.

    The index is recomputed here from each membrane table and must agree with the
    value the macro wrote.
    """
    table = cells.copy()
    for folder, column in (("registered", "index"), ("unregistered", "index_no_registration")):
        macro = pd.read_csv(results / folder / "fluctuation_index.csv").set_index("cell")
        table[column] = [fluctuation_index(*read_table(results / folder, c)[1:]) for c in table.cell]
        assert np.allclose(table[column], table.cell.map(macro["index"]), atol=1e-5), \
            f"{folder}: index does not match the macro"
        if folder == "registered":
            table["mean_radius_um"] = table.cell.map(macro.mean_radius_px) * table.um_per_px
    for file in ("half_max_edge.csv", "recentred_index.csv"):
        table = table.merge(pd.read_csv(results / file), on="cell", validate="one_to_one")
    return table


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
    """The main analysis and the four alternatives shown in Figure 3D."""
    main = table[table.in_main_analysis]
    return {
        "Main analysis": compare(main, "index"),
        "All 17 cells": compare(table, "index"),
        "Half-maximum edge": compare(main, "index_half_max_edge"),
        "Re-centred, not rotated": compare(main, "index_recentred"),
        "No registration": compare(main, "index_no_registration"),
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


def report(table, results):
    """All the numbers quoted in the text, as lines of text."""
    main = table[table.in_main_analysis]
    lines = []
    for name, r in analyses(table).items():
        lines.append(name)
        for fate, x in (("endoderm", r["endo"]), ("mesoderm", r["meso"])):
            lines.append(f"  {fate}: n={len(x)} mean={x.mean():.4f} SD={x.std(ddof=1):.4f} SEM={stats.sem(x):.4f} "
                         f"median={np.median(x):.4f} range={x.min():.4f}-{x.max():.4f}")
        percent = 100 / r["meso"].mean()
        lines.append(f"  difference={r['difference']:.4f} = {percent * r['difference']:.1f}% of the mesoderm mean "
                     f"[95% CI {percent * r['low']:.1f}, {percent * r['high']:.1f}]")
        lines.append(f"  Welch t={r['t']:.2f} df={r['df']:.1f} p={r['p']:.3f}; Mann-Whitney p={r['mann_whitney_p']:.3f}\n")

    r = analyses(table)["Main analysis"]
    design = r["pooled_sd"], len(r["endo"]), len(r["meso"])
    detectable = optimize.brentq(lambda d: power(d, *design) - 0.8, 1e-4, 0.2)
    lines.append(f"Difference detectable with 80% power: {100 * detectable / r['meso'].mean():.0f}% of the mesoderm mean")
    lines.append(f"Power for the {100 * MOUSE_EXCESS:.0f}% excess reported in mouse: "
                 f"{power(MOUSE_EXCESS * r['meso'].mean(), *design):.2f}")

    for name, group in [*main.groupby("cell_type"), ("all", main)]:
        change = 100 * (group["index"] / group.index_no_registration - 1)
        p = stats.wilcoxon(group["index"], group.index_no_registration).pvalue
        lines.append(f"Effect of registration, {name}: {change.mean():.0f}% "
                     f"(range {change.min():.0f} to {change.max():.0f}), paired Wilcoxon p={p:.4f}")

    times = [half_time(*read_table(results / "registered", c)[1:]) for c in main.cell]
    lines.append(f"Autocorrelation half-time: {min(times):.0f}-{max(times):.0f} s, median {np.median(times):.0f} s")
    for name, group in main.groupby("cell_type"):
        shift = group.centre_shift_um
        lines.append(f"Movement of the outline centre, {name}: mean {shift.mean():.1f} um ({shift.min():.1f}-{shift.max():.1f})")
    size = stats.pearsonr(main.mean_radius_um, main["index"])
    edge = stats.pearsonr(main["index"], main.index_half_max_edge)
    lines.append(f"Index against radius: r={size[0]:.2f} p={size[1]:.3f}")
    lines.append(f"Threshold against half-maximum edge: r={edge[0]:.2f} p={edge[1]:.4f}; "
                 f"the threshold edge lies {main.offset_um.mean():.2f} um further out")
    lines.append("\nMean index per movie")
    lines.append(main.groupby(["cell_type", "movie"])["index"].agg(["mean", "count"]).round(4).to_string())
    return "\n".join(lines) + "\n"


def main(results):
    table = load(results)
    columns = ["cell", "movie", "cell_type", "in_main_analysis", "index", "index_no_registration", "index_recentred",
               "index_half_max_edge", "mean_radius_um", "centre_shift_um", "excluded_angles"]
    table[columns].to_csv(results / "results_table.csv", index=False, float_format="%.4f")
    text = report(table, results)
    (results / "stats.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
