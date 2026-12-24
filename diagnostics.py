# diagnostics.py
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

# Load raw control methylation values
meth_ctrl = pd.read_csv("CG_raw_methylation_controls.csv", index_col=[0, 1, 2])
meth_ctrl = meth_ctrl.set_index('DMR', append=True)

# Normalize values per CpG
meth_ctrl_norm = meth_ctrl.div(meth_ctrl.mean(axis=1), axis=0)

# Convert to long format
meth_ctrl_norm_long = meth_ctrl_norm.stack().reset_index()
meth_ctrl_norm_long.columns = ["chrom", "start", "end", "DMR", "sample", "value"]

# Compute z-scores
meth_ctrl_norm_long["z_score"] = (
    meth_ctrl_norm_long
    .groupby(["chrom", "start", "end", "DMR"])["value"]
    .transform(lambda x: (x - x.mean()) / x.std(ddof=0))
)

# Flag z-score outliers > |3|
meth_ctrl_norm_long["flagged"] = meth_ctrl_norm_long["z_score"].abs() > 3

# Save long format with flags
meth_ctrl_norm_long.to_csv("controls_outliers.csv", index=False)

# Plot per-sample % flagged CpGs
summary = (
    meth_ctrl_norm_long
    .groupby("sample")["flagged"]
    .agg(["sum", "count"])
    .assign(percentage=lambda df: df["sum"] / df["count"] * 100)
    .sort_values("percentage", ascending=False)
)

plt.figure(figsize=(10, 6))
sns.barplot(x=summary.index, y=summary["percentage"], color="steelblue")
plt.axhline(0.54, color="red", linestyle="--", label="Expected (0.54%)")
plt.ylabel("% CpGs flagged (>3 SD)")
plt.xticks(rotation=90)
plt.title("Outlier CpGs per control sample (no filtering)")
plt.tight_layout()
plt.savefig("flagged_outlier_cpgs_per_sample_nofiltering.png", dpi=150)
plt.close()

# Plot raw methylation values per DMR with per-sample color
os.makedirs("figures/controls_raw", exist_ok=True)

for dmr in meth_ctrl.index.get_level_values("DMR").unique():
    try:
        dmr_data = meth_ctrl.xs(dmr, level="DMR", drop_level=False).reset_index()
    except KeyError:
        continue

    if dmr_data.empty:
        continue

    dmr_data["CpG"] = dmr_data[["chrom", "start", "end"]].astype(str).agg("_".join, axis=1)
    dmr_long = dmr_data.melt(
        id_vars=["chrom", "start", "end", "DMR", "CpG"],
        var_name="sample",
        value_name="methylation"
    ).dropna().sort_values("start")

    fig, ax = plt.subplots(figsize=(10, 4))
    for sample in dmr_long["sample"].unique():
        sub = dmr_long[dmr_long["sample"] == sample]
        ax.plot(sub["start"], sub["methylation"], label=sample, linewidth=1.0, alpha=0.8)

    ax.set_ylim(0, 100)
    ax.set_xlim(dmr_long["start"].min() - 300, dmr_long["start"].max() + 300)
    ax.set_xlabel("Genomic position (bp)")
    ax.set_ylabel("Methylation (%)")
    ax.set_title(f"{dmr} – Raw methylation in controls")
    ax.legend(fontsize=6, ncol=4, loc='upper center', bbox_to_anchor=(0.5, -0.15))

    import matplotlib.ticker as mticker
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{int(x):,}"))

    plt.tight_layout()
    safe_dmr = dmr.replace("/", "_").replace(":", "_")
    plt.savefig(f"figures/controls_raw/{safe_dmr}_raw_plot.png", dpi=150)
    plt.close()
