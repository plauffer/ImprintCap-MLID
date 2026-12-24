import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import os
import sys

# --- DMR grouping and order ---
dmr_group_order = pd.DataFrame({
    "DMR": [
        "PLAGL1:alt-TSS-DMR", "GRB10:alt-TSS-DMR", "MEST:alt-TSS-DMR", "H19/IGF2:IG-DMR", "KCNQ1OT1:TSS-DMR",
        "MEG3/DLK1:IG-DMR", "MEG3:TSS-DMR", "MEG8:Int2-DMR", "MKRN3:TSS-DMR",
        "MAGEL2:TSS-DMR", "NDN:TSS-DMR", "SNRPN:alt-TSS-DMR", "SNURF:TSS-DMR", "ZNF597:3'DMR", "ZNF597:TSS-DMR","GNAS-A/B:TSS-DMR",
        "GNAS-AS1:TSS-DMR", "GNAS-NESP:TSS-DMR", "GNAS-XL:Ex1-DMR",
        "PPIEL:Ex1-DMR", "DIRAS3:Ex2-DMR", "DIRAS3:TSS-DMR", "ZDBF2/GPR1:IG-DMR", "NAP1L5:TSS-DMR",
        "FAM50B:TSS-DMR", "HTR5A:TSS-DMR", "PEG10:TSS-DMR", "ERLIN2:Int6-DMR", "PEG13:TSS-DMR",
        "FANCC:Int1-DMR", "INPP5F:Int2-DMR", "IGF2:Ex9-DMR", "IGF2:alt-TSS-DMR", "RB1:Int2-DMR",
        "IGF1R:Int2-DMR",  "PEG3:TSS-DMR", "ZNF331:alt-TSS-DMR1",
        "ZNF331:alt-TSS-DMR2", "NNAT:TSS-DMR", "MCTS2P:TSS-DMR", "L3MBTL1:alt-TSS-DMR",
        "WRB:alt-TSS-DMR", "SNU13:alt-TSS-DMR", "IGF2R:Int2-DMR", "VTRNA2-1:DMR", "WDR27:Int13-DMR"
    ],
    "Group": (
        ["Disease-associated"] * 19 +
        ["Non-disease"] * 24 +
        ["Aberrant controls"] * 3
    )
})

dmr_order = dmr_group_order["DMR"].tolist()

# Output dirs
os.makedirs("figures/zscore_plots", exist_ok=True)
os.makedirs("tables", exist_ok=True)

# Load data
ctrl = pd.read_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv", index_col=[0, 1, 2, 3])
patients_raw = pd.read_csv("CG_methylation_patients_filtered_min5cpgs_varfilter.csv", index_col=[0, 1, 2, 3])
# All eligible patients supplied in the patient input directory are analysed.

# Apply CpG-wise median shift based on stable DMRs or fallback to patient median
patients = patients_raw.copy()
ctrl_means = ctrl.mean(axis=1)

# Get DMR labels from MultiIndex
dmr_labels = patients_raw.index.get_level_values("DMR")

# Name shifts for later use
shifts = {}

for p in patients.columns:
    patient_vals = patients_raw[p]
    patient_dmr_means = patient_vals.groupby(dmr_labels).mean()

    # DMRs in 40–60% range
    stable_dmrs = patient_dmr_means[(patient_dmr_means >= 40) & (patient_dmr_means <= 60)].index
    use_cpgs = dmr_labels.isin(stable_dmrs)

    if len(stable_dmrs) >= 5:
        shared = use_cpgs & patient_vals.notna() & ctrl_means.notna()
        shift = (ctrl_means[shared] - patient_vals[shared]).median()
    else:
        # Fallback logic: distinguish GW UPD from noisy profile
        all_vals = patient_vals[patient_vals.notna()]
        extreme_frac = ((all_vals < 15) | (all_vals > 85)).mean()

        if extreme_frac > 0.5:
            # Likely GW UPD: don't shift
            shift = 0
            print(f"{p}: Likely GW UPD (extreme CpGs = {extreme_frac:.1%}), skipping shift")
        else:
            # Likely noisy profile: shift to 50%
            shift = 50 - all_vals.median()
            print(f"{p}: Poor profile (extreme CpGs = {extreme_frac:.1%}), applying median shift")

    shifts[p] = shift
    patients[p] = np.clip(patient_vals + shift, 0, 100)

# Compute control DMR-wise means
control_dmr_mean = ctrl.groupby("DMR").mean()
patient_dmr_mean = patients.groupby("DMR").mean()

# Dataframe of methylation values
# Compute control DMR means
control_dmr_mean = ctrl.groupby("DMR").mean()

# Prepare containers
centered_results = {}
raw_results = {}

for p in patients.columns:
    # Uncorrected patient DMR mean
    patient_vals_raw = patients_raw[p]
    dmr_means_raw = patient_vals_raw.groupby(dmr_labels).mean()
    raw_results[p] = dmr_means_raw

    # Corrected patient DMR mean and centering
    patient_vals_corrected = patients[p]
    dmr_means_corrected = patient_vals_corrected.groupby(dmr_labels).mean()
    centered = dmr_means_corrected - control_dmr_mean.mean(axis=1) + 50
    centered_results[p] = centered

# Write to CSV

pd.DataFrame.from_dict(raw_results, orient="index").T.reindex(dmr_group_order["DMR"]).T.to_csv("tables/patients_methylation_per_dmr_uncorrected.csv")
pd.DataFrame.from_dict(centered_results, orient="index").T.reindex(dmr_group_order["DMR"]).T.to_csv("tables/patients_methylation_per_dmr_centered.csv")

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

# Compute robust stats per CpG
robust_means, robust_stds = zip(*ctrl.apply(robust_stats, axis=1))
ctrl_robust = pd.DataFrame({"mean": robust_means, "sd": robust_stds}, index=ctrl.index).reset_index()
ctrl_means = ctrl_robust.set_index(["chrom", "start", "end", "DMR"])["mean"]
ctrl_sds = ctrl_robust.set_index(["chrom", "start", "end", "DMR"])["sd"]

# Calculate z-scores
zscores = (patients.subtract(ctrl_means, axis=0)).divide(ctrl_sds, axis=0).reset_index()
patient_cols = zscores.columns.difference(['chrom', 'start', 'end', 'DMR'])
dmr_zscores = zscores.groupby("DMR")[patient_cols].mean().reindex(dmr_group_order["DMR"])
dmr_zscores.to_csv("tables/z_matrix.csv")

# Mean methylation per DMR
mean_methylation = patients.groupby("DMR").mean().reindex(dmr_group_order["DMR"])

# Histogram of all z-scores
plt.figure(figsize=(6, 4))
sns.histplot(dmr_zscores.values.flatten(), bins=50, color="steelblue")
plt.title("Distribution of patient z-scores")
plt.xlabel("z-score")
plt.xticks(np.arange(-10, 11, 1), fontsize=5)
plt.tight_layout()
plt.savefig("figures/zscore_plots/zscore_histogram.png", dpi=150)
plt.close()

# Boxplot per patient
plt.figure(figsize=(6, max(4, len(dmr_zscores.columns)*0.4)))
sns.boxplot(data=dmr_zscores.T, orient="h", showfliers=False)
plt.axvline(0, color="grey", linestyle="--", linewidth=1)
plt.axvline(-1.5, color="lightgrey", linestyle="--", linewidth=1)
plt.axvline(1.5, color="lightgrey", linestyle="--", linewidth=1)
plt.title("Z-score distribution per patient")
plt.xlabel("z-score")
plt.tight_layout()
plt.savefig("figures/zscore_plots/zscore_boxplot.png", dpi=150)
plt.close()

# Hierarchical classification function
def classify_hierarchical(z, methyl):
    if pd.isna(methyl) and pd.isna(z):
        return "not scorable"
    if not pd.isna(methyl):
        if methyl > 90:
            return "GOM"
        elif methyl < 10:
            return "LOM"
    if not pd.isna(z):
        if z > 5:
            return "pGOM"
        elif z > 3:
            return "mGOM"
        elif z < -5:
            return "pLOM"
        elif z < -3:
            return "mLOM"
        else:
            return "normal"
    return "normal"

# Apply classification
classification = pd.DataFrame(index=dmr_zscores.index)
for patient in dmr_zscores.columns:
    classification[patient] = [
        classify_hierarchical(z, m)
        for z, m in zip(dmr_zscores[patient], mean_methylation[patient])
    ]
classification.T.to_csv("tables/per_sample_dmr_classification_combined.csv")

# Color mapping for heatmap
class_colors = {
    "GOM": "#B20000",
    "pGOM": "#E06666",
    "mGOM": "#FFB3CC",
    "normal": "white",
    "mLOM": "#A6C8FF",
    "pLOM": "#5B9BD5",
    "LOM": "#003366",
    "not scorable": "lightgrey"
}
class_order = list(class_colors.keys())
class_code = {k: i for i, k in enumerate(class_order)}

# Prepare heatmap data
heatmap_data = classification.copy()
heatmap_numeric = heatmap_data.apply(lambda col: col.map(class_code).astype(float))

# Plot heatmap with horizontal lines for group boundaries
plt.figure(figsize=(len(heatmap_numeric.columns)*0.4 + 4, len(heatmap_numeric)*0.2 + 4))
sns.heatmap(
    heatmap_numeric,
    cmap=[class_colors[k] for k in class_order],
    vmin=0,
    vmax=len(class_order) - 1,
    linewidths=0.5,
    linecolor="grey",
    cbar=False
)
legend_handles = [mpatches.Patch(color=class_colors[k], label=k) for k in class_order]
plt.legend(
    handles=legend_handles,
    title="Classification",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    borderaxespad=0
)

# Add group boundary lines (correct Y locations)
plt.axhline(y=19, color="black", linewidth=2)
plt.axhline(y=43, color="black", linewidth=2)

plt.title("Classification")
plt.xticks(rotation=90)
plt.yticks(fontsize=6)
plt.tight_layout()
plt.savefig("figures/zscore_plots/heatmap.png", dpi=150)
plt.close()
