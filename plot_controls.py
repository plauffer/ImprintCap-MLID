import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

# Define robust stats function
def robust_stats(row, max_outliers=1):
    values = row.values
    values = values[~np.isnan(values)]  # remove NaNs
    if len(values) <= max_outliers + 2:
        return np.nan, np.nan  # too few values
    diffs = np.abs(values - np.nanmedian(values))
    keep_idx = np.argsort(diffs)[:-max_outliers]
    trimmed = values[keep_idx]
    return np.nanmean(trimmed), np.nanstd(trimmed)

# Load new most-stable-fraction filtering result
filtered_stable = pd.read_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv")
filtered_stable = filtered_stable.set_index(['chrom', 'start', 'end', 'DMR'])
kept_stable = set(filtered_stable.index)

# Output folder
os.makedirs("figures/controls", exist_ok=True)

# Loop over DMRs
for dmr in filtered_stable.index.get_level_values("DMR").unique():
    try:
        dmr_data = filtered_stable.xs(dmr, level="DMR", drop_level=False).reset_index()
    except KeyError:
        continue

    # Prepare long format
    dmr_data["CpG"] = dmr_data[["chrom", "start", "end"]].astype(str).agg("_".join, axis=1)
    dmr_long = dmr_data.melt(
        id_vars=["chrom", "start", "end", "DMR", "CpG"],
        var_name="sample",
        value_name="methylation"
    ).dropna()
    dmr_long = dmr_long.sort_values("start")

    if dmr_long.empty:
        continue

    # Compute robust stats
    dmr_pivot = dmr_long.pivot(index=["chrom", "start", "end", "DMR", "CpG"], columns="sample", values="methylation")
    stats_df = dmr_pivot.apply(robust_stats, axis=1, result_type="expand").rename(columns={0: "mean", 1: "sd"}).reset_index()

    # Use chromosome and gene name for title
    chrom = dmr_data["chrom"].iloc[0]
    gene_name = dmr.split(":")[0]

    # Plot
    fig, ax = plt.subplots(figsize=(10, 4))
    for sample in dmr_long["sample"].unique():
        sub = dmr_long[dmr_long["sample"] == sample]
        ax.plot(sub["start"], sub["methylation"], color="lightgrey", linewidth=0.6, alpha=0.6)

    ax.errorbar(
        stats_df["start"], stats_df["mean"], yerr=stats_df["sd"],
        fmt='o', markersize=4, color='black', ecolor='grey', elinewidth=0.7, capsize=2
    )

    ax.set_ylim(0, 100)
    ax.set_xlim(stats_df["start"].min() - 300, stats_df["start"].max() + 300)
    ax.set_xlabel("Genomic position (bp)")
    ax.set_ylabel("Methylation (%)")
    ax.set_title(f"{dmr} ({chrom}) – Filtered CpGs in controls")
    import matplotlib.ticker as mticker
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}"))

    plt.tight_layout()
    safe_dmr = dmr.replace("/", "_").replace(":", "_")
    plt.savefig(f"figures/controls/{safe_dmr}_simple_plot.png", dpi=150)
    plt.close()