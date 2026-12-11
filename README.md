# Artgen

Python workflow for summarizing individual tumor volumes from an Excel workbook, plotting growth over time, and comparing groups at a terminal measurement.

## Run

Use Python 3.11 or later.

```sh
python -m pip install -r requirements.txt
cp config.example.json config.local.json
python castem_analysis.py experiment.xlsx --config config.local.json --output results
```

In `config.local.json`, set the worksheet name, the first and last Excel row for each group, and the column containing individual volumes for each measurement day. The example uses fictional groups and a sample worksheet layout.

| Setting | Meaning |
|---|---|
| `groups` | Group names and their inclusive ranges of animal rows. |
| `measurements` | Observation day and Excel volume column for each point. |
| `control_group` | Group used as the reference for volume inhibition on each day. |
| `terminal_day` | Configured measurement day used for the terminal comparison. |
| `inoculation_day` | Optional day for a schematic zero on the growth plot. Use `null` to omit the point. |
| `alpha` | Threshold for labeling Games–Howell pairwise results. |

Use one row per animal within a group, with volumes in mm³ and blank cells for missing measurements. Select only individual animal rows. The script reads the cached values in formula cells, so save a recalculated workbook before running it.

## Results

- `measurements.csv` contains individual measurements and the reference mean for each day.
- `group_summary.csv` contains counts, descriptive statistics, and tumor volume inhibition (TVI) by day and group.
- `terminal_welch.csv` and `terminal_pairwise.csv` contain Welch ANOVA and Games–Howell results on log volumes. The pairwise ratio is the geometric mean of group A divided by that of group B. Games–Howell p-values account for comparisons across all groups.
- The PNG figures show growth (mean ± SD), terminal individual volumes (median and interquartile range), and terminal Q–Q plots on the log scale.

TVI is calculated as `100 × (1 − individual volume / same-day control mean)`. The terminal log-scale comparison uses one positive measured volume per animal. An optional schematic zero is used only for drawing the growth plot.
