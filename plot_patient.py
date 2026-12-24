import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

# Load data
ctrl = pd.read_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv", index_col=[0,1,2,3])
patients = pd.read_csv("CG_methylation_patients_filtered.csv", index_col=[0,1,2,3])

# Robust stats function: exclude worst outlier per CpG
def robust_stats(row, max_outliers=1):
    # Identify absolute deviations from median
    values = row.values
    values = values[~np.isnan(values)]  # remove NaNs manually
    if len(values) <= max_outliers + 2:
        return np.nan, np.nan  # too few values to assess
    # Indices to keep
    diffs = np.abs(values - np.nanmedian(values))
    keep_idx = np.argsort(diffs)[:-max_outliers]
    trimmed = values[keep_idx]
    return np.nanmean(trimmed), np.nanstd(trimmed)

# Compute robust stats
robust_means, robust_stdevs = zip(*ctrl.apply(robust_stats, axis=1))
ctrl_robust = pd.DataFrame({
    "control_mean": robust_means,
    "control_sd": robust_stdevs
}, index=ctrl.index)
ctrl_robust["lower"] = ctrl_robust["control_mean"] - 3 * ctrl_robust["control_sd"]
ctrl_robust["upper"] = ctrl_robust["control_mean"] + 3 * ctrl_robust["control_sd"]
ctrl_robust = ctrl_robust.reset_index()

# Function to check if patient has ≥5 consecutive CpGs in DMR
def get_valid_dmrs(patient_series, min_consecutive=5, gap=150):
    df = patient_series.dropna().reset_index()
    df = df.sort_values(["DMR", "start"])
    valid = []
    for dmr, group in df.groupby("DMR"):
        starts = group["start"].values
        diffs = np.diff(starts)
        run = 1
        max_run = 1
        for d in diffs:
            if d <= gap:
                run += 1
                max_run = max(max_run, run)
            else:
                run = 1
        if max_run >= min_consecutive:
            valid.append(dmr)
    return valid

# Plotting function
def plot_patient(patient_id, min_consecutive=5, min_width=5, save_dir="figures/patient_methylation_plots"):
    os.makedirs(save_dir, exist_ok=True)

    patient_vals = patients[[patient_id]].dropna()
    all_dmrs = patient_vals.index.get_level_values("DMR").unique()
    valid_dmrs = get_valid_dmrs(patient_vals[patient_id], min_consecutive)
    skipped_dmrs = sorted(set(all_dmrs) - set(valid_dmrs))

    if skipped_dmrs:
        print(f"Patient {patient_id} — skipped DMRs (too few consecutive CpGs): {', '.join(skipped_dmrs)}")

    if not valid_dmrs:
        print(f"Patient {patient_id} — no DMRs passed filtering, skipping plot.")
        return

    df_patient = patient_vals.loc[patient_vals.index.get_level_values("DMR").isin(valid_dmrs)].reset_index()
    df_stats = ctrl_robust[ctrl_robust["DMR"].isin(valid_dmrs)]

    df = df_patient.merge(df_stats, on=["chrom", "start", "end", "DMR"])
    df["cpg_index"] = df.groupby("DMR")["start"].rank("dense").astype(int)

    dmr_lengths = df.groupby("DMR").agg(n_cpg=("cpg_index", "max")).reset_index()
    dmr_lengths["width"] = dmr_lengths["n_cpg"].clip(lower=20)
    dmr_lengths["x_start"] = dmr_lengths["width"].cumsum().shift(fill_value=0)
    dmr_lengths["x_end"] = dmr_lengths["x_start"] + dmr_lengths["width"]
    dmr_lengths["mid"] = (dmr_lengths["x_start"] + dmr_lengths["x_end"]) / 2

    df = df.merge(dmr_lengths[["DMR", "x_start"]], on="DMR")
    df = df.sort_values(["DMR", "start"])
    df["global_x"] = df.groupby("DMR").cumcount() + df["x_start"]

    plt.figure(figsize=(12, 4))
    for dmr in df["DMR"].unique():
        sub = df[df["DMR"] == dmr]
        plt.fill_between(sub["global_x"], sub["lower"], sub["upper"], color="lightgrey", label="_nolegend_")
        plt.scatter(sub["global_x"], sub[patient_id], label=dmr, s=4)  # smaller points here

    for x in dmr_lengths["x_start"]:
        plt.axvline(x - 0.5, color="black", linewidth=0.4)

    plt.xticks(dmr_lengths["mid"], labels=[f"{d} ({n})" for d, n in zip(dmr_lengths["DMR"], dmr_lengths["n_cpg"])], rotation=90, ha="right", fontsize=6)
    plt.xlim(df["global_x"].min() - 0.5, df["global_x"].max() + 0.5)
    plt.tight_layout()
    plt.ylabel("Methylation (%)")
    plt.title(f"Methylation profile – {patient_id}")
    plt.tight_layout()
    plt.savefig(f"{save_dir}/{patient_id}_methylation.png", dpi=150)
    plt.close()

# Run for all patients
if __name__ == "__main__":
    for patient_id in patients.columns:
        plot_patient(patient_id)
