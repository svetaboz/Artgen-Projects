#!/usr/bin/env python3
"""Summarize tumor volumes from a configurable Excel worksheet."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from openpyxl import load_workbook
from openpyxl.utils import column_index_from_string
import pandas as pd
from scipy import stats


def read_measurements(workbook_path, config):
    """Return one row per animal and measurement day."""
    measurements = [
        (item["day"], column_index_from_string(item["column"]))
        for item in config["measurements"]
    ]
    days = [day for day, _ in measurements]
    if not days or len(set(days)) != len(days) or config["terminal_day"] not in days:
        raise ValueError("Configure distinct measurement days and a terminal day among them.")
    if config["control_group"] not in config["groups"]:
        raise ValueError("The control group must be one of the configured groups.")

    book = load_workbook(workbook_path, read_only=True, data_only=True)
    records = []
    try:
        sheet = book[config["sheet"]]
        for group, (first_row, last_row) in config["groups"].items():
            if not 1 <= first_row <= last_row:
                raise ValueError(f"Invalid Excel row range for {group!r}.")
            rows = sheet.iter_rows(
                min_row=first_row, max_row=last_row,
                max_col=max(column for _, column in measurements),
                values_only=True,
            )
            for row, values in enumerate(rows, start=first_row):
                for day, column in measurements:
                    records.append({
                        "group": group,
                        "source_row": row,
                        "animal_id": f"{group}_{row}",
                        "day": day,
                        "volume_mm3": values[column - 1],
                    })
    finally:
        book.close()

    data = pd.DataFrame(records)
    data["volume_mm3"] = pd.to_numeric(data["volume_mm3"])
    measured = data["volume_mm3"].dropna()
    if not np.isfinite(measured).all() or measured.lt(0).any():
        raise ValueError("Measured volumes must be finite and nonnegative.")
    return data


def summarize(data, control_group):
    control_means = (
        data.loc[data["group"].eq(control_group)]
        .groupby("day")["volume_mm3"].mean()
    )
    data["control_mean_mm3"] = data["day"].map(control_means)
    denominator = data["control_mean_mm3"].where(data["control_mean_mm3"].gt(0))
    data["tvi_pct"] = 100 * (1 - data["volume_mm3"] / denominator)
    return data.groupby(["group", "day"], as_index=False).agg(
        n=("volume_mm3", "count"),
        mean_mm3=("volume_mm3", "mean"),
        sd_mm3=("volume_mm3", "std"),
        median_mm3=("volume_mm3", "median"),
        mean_tvi_pct=("tvi_pct", "mean"),
        sd_tvi_pct=("tvi_pct", "std"),
        median_tvi_pct=("tvi_pct", "median"),
    )


def compare_terminal(data, terminal_day, groups, alpha):
    terminal = data.loc[data["day"].eq(terminal_day)].dropna(subset=["volume_mm3"]).copy()
    if terminal["volume_mm3"].le(0).any():
        raise ValueError("The log-scale terminal comparison requires positive measured volumes.")

    terminal["log_volume"] = np.log(terminal["volume_mm3"])
    samples = [terminal.loc[terminal["group"].eq(group), "log_volume"] for group in groups]
    if len(samples) < 2 or any(len(sample) < 2 or sample.nunique() < 2 for sample in samples):
        raise ValueError("Each group needs at least two distinct measured terminal volumes.")

    overall = stats.f_oneway(*samples, equal_var=False)
    pairwise = stats.tukey_hsd(*samples, equal_var=False)
    pairs = pd.DataFrame([
        {
            "group_a": groups[i],
            "group_b": groups[j],
            "ratio_a_to_b": np.exp(pairwise.statistic[i, j]),
            "p_adjusted": pairwise.pvalue[i, j],
            "significant": pairwise.pvalue[i, j] < alpha,
        }
        for i, j in combinations(range(len(groups)), 2)
    ])
    return terminal, overall, pairs


def save_figure(fig, path):
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_qq(terminal, groups, output):
    columns = min(4, len(groups))
    rows = (len(groups) + columns - 1) // columns
    fig, axes = plt.subplots(
        rows, columns, figsize=(3.4 * columns, 3.2 * rows),
        squeeze=False, layout="constrained",
    )
    for ax, group in zip(axes.flat, groups):
        sample = terminal.loc[terminal["group"].eq(group), "log_volume"]
        stats.probplot(sample, dist="norm", plot=ax)
        ax.set_title(group)
    for ax in axes.flat[len(groups):]:
        ax.set_visible(False)
    save_figure(fig, output / "terminal_qq.png")


def plot_growth(summary, groups, inoculation_day, output):
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    for group in groups:
        part = summary.loc[summary["group"].eq(group)].sort_values("day")
        x, y, error = (part[column].tolist() for column in ("day", "mean_mm3", "sd_mm3"))
        if inoculation_day is not None:
            x.insert(0, inoculation_day)
            y.insert(0, 0)
            error.insert(0, np.nan)
        ax.errorbar(x, y, yerr=error, fmt="o-", capsize=3, label=group)
    ax.set(xlabel="Observation day", ylabel="Tumor volume (mm³)", title="Mean ± SD")
    ax.grid(axis="y", alpha=0.2)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1, 1))
    save_figure(fig, output / "tumor_growth.png")


def plot_terminal(terminal, groups, output):
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    for position, group in enumerate(groups):
        values = terminal.loc[terminal["group"].eq(group), "volume_mm3"]
        ax.scatter(position + np.linspace(-0.15, 0.15, len(values)), values, alpha=0.8)
        q1, median, q3 = values.quantile([0.25, 0.5, 0.75])
        ax.errorbar(
            position, median, yerr=[[median - q1], [q3 - median]],
            fmt="_", markersize=16, color="black", capsize=4, zorder=5,
        )
    ax.set_xticks(range(len(groups)), labels=groups)
    ax.set(ylabel="Terminal tumor volume (mm³)", title="Individual animals · median and IQR")
    ax.grid(axis="y", alpha=0.2)
    save_figure(fig, output / "terminal_volumes.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="Input Excel workbook (.xlsx)")
    parser.add_argument("--config", type=Path, required=True, help="Experiment settings (JSON)")
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()

    config = json.loads(args.config.read_text(encoding="utf-8"))
    groups = list(config["groups"])
    alpha = config.get("alpha", 0.05)
    data = read_measurements(args.workbook, config)
    summary = summarize(data, config["control_group"])
    terminal, overall, pairs = compare_terminal(data, config["terminal_day"], groups, alpha)

    args.output.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output / "measurements.csv", index=False)
    summary.to_csv(args.output / "group_summary.csv", index=False)
    pd.DataFrame([{"welch_f": overall.statistic, "p_value": overall.pvalue}]).to_csv(
        args.output / "terminal_welch.csv", index=False
    )
    pairs.to_csv(args.output / "terminal_pairwise.csv", index=False)
    plot_qq(terminal, groups, args.output)
    plot_growth(summary, groups, config.get("inoculation_day"), args.output)
    plot_terminal(terminal, groups, args.output)
    print(f"Results written to {args.output}")


if __name__ == "__main__":
    main()
