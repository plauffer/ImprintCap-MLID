import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import sys

# Define group assignment
dmr_groups = {
    "PLAGL1:alt-TSS-DMR": "Disease-associated",
    "GRB10:alt-TSS-DMR": "Disease-associated",
    "MEST:alt-TSS-DMR": "Disease-associated",
    "H19/IGF2:IG-DMR": "Disease-associated",
    "KCNQ1OT1:TSS-DMR": "Disease-associated",
    "KCNQ1OT1 MLPA": "Disease-associated",
    "MEG3/DLK1:IG-DMR": "Disease-associated",
    "MEG3:TSS-DMR": "Disease-associated",
    "MEG8:Int2-DMR": "Disease-associated",
    "MKRN3:TSS-DMR": "Disease-associated",
    "MAGEL2:TSS-DMR": "Disease-associated",
    "NDN:TSS-DMR": "Disease-associated",
    "SNRPN:alt-TSS-DMR": "Disease-associated",
    "SNURF:TSS-DMR": "Disease-associated",
    "ZNF597:3'DMR": "Disease-associated",
    "ZNF597:TSS-DMR": "Disease-associated",
    "GNAS-A/B:TSS-DMR": "Disease-associated",
    "GNAS-AS1:TSS-DMR": "Disease-associated",
    "GNAS-NESP:TSS-DMR": "Disease-associated",
    "GNAS-XL:Ex1-DMR": "Disease-associated",
    "PPIEL:Ex1-DMR": "Not disease associated",
    "DIRAS3:Ex2-DMR": "Not disease associated",
    "DIRAS3:TSS-DMR": "Not disease associated",
    "ZDBF2/GPR1:IG-DMR": "Not disease associated",
    "NAP1L5:TSS-DMR": "Not disease associated",
    "FAM50B:TSS-DMR": "Not disease associated",
    "HTR5A:TSS-DMR": "Not disease-associated",
    "PEG10:TSS-DMR": "Not disease-associated",
    "ERLIN2:Int6-DMR": "Not disease-associated",
    "PEG13:TSS-DMR": "Not disease-associated",
    "FANCC:Int1-DMR": "Not disease-associated",
    "INPP5F:Int2-DMR": "Not disease-associated",
    "IGF2:Ex9-DMR": "Not disease-associated",
    "IGF2:alt-TSS-DMR": "Not disease-associated",
    "RB1:Int2-DMR": "Not disease-associated",
    "IGF1R:Int2-DMR": "Not disease-associated",
    "PEG3:TSS-DMR": "Not disease-associated",
    "ZNF331:alt-TSS-DMR1": "Not disease-associated",
    "ZNF331:alt-TSS-DMR2": "Not disease-associated",
    "NNAT:TSS-DMR": "Not disease-associated",
    "MCTS2P:TSS-DMR": "Not disease-associated",
    "L3MBTL1:alt-TSS-DMR": "Not disease-associated",
    "WRB:alt-TSS-DMR": "Not disease-associated",
    "SNU13:alt-TSS-DMR": "Not disease-associated",
    "IGF2R:Int2-DMR": "Not diseas-associated (aberrant controls)",
    "VTRNA2-1:DMR": "Not diseas-associated (aberrant controls)",
    "WDR27:Int13-DMR": "Not diseas-associated (aberrant controls)"
}

custom_order = list(dmr_groups.keys())

group_colors = {
    "Disease-associated": "lightblue",
    "Not disease associated": "lightgreen",
    "Not disease-associated": "lightgreen",
    "Not diseas-associated (aberrant controls)": "lightcoral"
}

# Name shifts for later use
shifts = {}

# Load data
ctrl = pd.read_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv", index_col=[0,1,2,3])
patients_raw = pd.read_csv("CG_methylation_patients_filtered.csv", index_col=[0,1,2,3])

# Apply CpG-wise median shift based on stable DMRs or fallback to patient median
patients = patients_raw.copy()
ctrl_means = ctrl.mean(axis=1)

# Get DMR labels from MultiIndex
dmr_labels = patients_raw.index.get_level_values("DMR")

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

# Compute robust stats
def robust_stats(row, max_outliers=1):
    values = row.dropna().values
    if len(values) <= max_outliers + 2:
        return np.nan, np.nan
    diffs = np.abs(values - np.median(values))
    keep_idx = np.argsort(diffs)[:-max_outliers]
    trimmed = values[keep_idx]
    return np.mean(trimmed), np.std(trimmed)

robust_means, robust_stdevs = zip(*ctrl.apply(robust_stats, axis=1))
ctrl_robust = pd.DataFrame({
    "control_mean": robust_means,
    "control_sd": robust_stdevs
}, index=ctrl.index)
ctrl_robust["lower"] = ctrl_robust["control_mean"] - 3 * ctrl_robust["control_sd"]
ctrl_robust["upper"] = ctrl_robust["control_mean"] + 3 * ctrl_robust["control_sd"]
ctrl_robust = ctrl_robust.reset_index()

# Plot function
def plot_patient(patient_id, shifts, save_dir="figures/patient_methylation_plots_dualpanel"):
    os.makedirs(save_dir, exist_ok=True)

    if patient_id not in patients.columns or patient_id not in patients_raw.columns:
        print(f"Skipping {patient_id}: not found in data.")
        return

    def build_plot_df(methylation_df):
        vals = methylation_df[[patient_id]].reset_index()
        df = ctrl_robust.copy().merge(vals, how="left", on=["chrom", "start", "end", "DMR"])

        valid_dmrs = [dmr for dmr in custom_order if dmr in df["DMR"].unique()]
        df = df[df["DMR"].isin(valid_dmrs)]
        df["DMR_order"] = df["DMR"].apply(lambda d: custom_order.index(d) if d in custom_order else -1)
        df = df.sort_values(["DMR_order", "start"]).reset_index(drop=True)
        df["cpg_index"] = df.groupby("DMR")["start"].rank("dense").astype(int)

        dmr_lengths = df.groupby("DMR", sort=False).agg(
            n_cpg=("cpg_index", "max"),
            chrom=("chrom", "first")
        ).reset_index()
        dmr_lengths["order"] = dmr_lengths["DMR"].apply(lambda d: custom_order.index(d) if d in custom_order else -1)
        dmr_lengths = dmr_lengths.sort_values("order").reset_index(drop=True)
        dmr_lengths["width"] = dmr_lengths["n_cpg"].clip(lower=20)
        dmr_lengths["x_start"] = dmr_lengths["width"].cumsum().shift(fill_value=0)
        dmr_lengths["x_end"] = dmr_lengths["x_start"] + dmr_lengths["width"]
        dmr_lengths["mid"] = (dmr_lengths["x_start"] + dmr_lengths["x_end"]) / 2
        dmr_lengths["group"] = dmr_lengths["DMR"].map(dmr_groups)
        dmr_lengths["label"] = dmr_lengths["DMR"] + " (" + dmr_lengths["chrom"].astype(str) + ")"

        df = df.merge(dmr_lengths[["DMR", "x_start"]], on="DMR")
        df["global_x"] = df.groupby("DMR").cumcount() + df["x_start"]

        return df, dmr_lengths

    # Create plot data for raw and corrected
    df_raw, dmr_lengths = build_plot_df(patients_raw)
    df_corrected, _ = build_plot_df(patients)

    fig, (ax1, ax2) = plt.subplots(nrows=2, figsize=(12, 6), sharex=True)

    def plot_panel(ax, df, title):
        for group, color in group_colors.items():
            group_df = dmr_lengths[dmr_lengths["group"] == group]
            if not group_df.empty:
                x_start = group_df["x_start"].min()
                x_end = group_df["x_end"].max()
                ax.axvspan(x_start, x_end, color=color, alpha=0.1)

        for dmr in df["DMR"].unique():
            sub = df[df["DMR"] == dmr]
            ax.fill_between(sub["global_x"], sub["lower"], sub["upper"], color="lightgrey", label="_nolegend_")
            ax.scatter(sub["global_x"], sub[patient_id], label="_nolegend_", s=4)

        for x in dmr_lengths["x_start"]:
            ax.axvline(x - 0.5, color="black", linewidth=0.4)

        ax.set_ylim(-5, 105)
        ax.set_ylabel("Methylation (%)", fontsize=9)
        ax.set_title(title, fontsize=10)

    plot_panel(ax1, df_raw, f"Raw methylation – {patient_id}")
    plot_panel(ax2, df_corrected, f"Corrected methylation – {patient_id} ({shifts[patient_id]:+.1f}%)")

    plt.xticks(dmr_lengths["mid"], labels=dmr_lengths["label"], rotation=90, ha="right", fontsize=6)
    plt.xlim(df_corrected["global_x"].min() - 0.5, df_corrected["global_x"].max() + 0.5)
    plt.tight_layout()
    plt.savefig(f"{save_dir}/{patient_id}_methylation_dualpanel.png", dpi=150)
    plt.close()

# Run for all patients
if __name__ == "__main__":
    for patient_id in patients.columns:
        plot_patient(patient_id, shifts)
