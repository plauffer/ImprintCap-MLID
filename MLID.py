# Input files: CG.annot.txt and separate patient/control bedGraph directories
# Run from the directory containing raw_calls/, CG.annot.txt

import os
import glob
from pathlib import Path
import subprocess
import sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
from math import ceil
sns.set_style('darkgrid')

### Define functions
def get_dataframe_meth(fn, sampleID):
    df = pd.read_csv(
        fn,
        sep='\t',
        skiprows=1,
        header=None,
        names=f'chrom start end {sampleID} cov_m cov_c'.split(),
        usecols=[0, 1, 2, 3],
        index_col='chrom start end'.split(),
        )
    return df

def get_dataframe_coverage(fn, sampleID):
    df = pd.read_csv(
        fn,
        sep='\t',
        skiprows=1,
        header=None,
        names=f'chrom start end {sampleID} cov_m cov_c'.split(),
        usecols=[0, 1, 2, 4, 5],
        index_col='chrom start end'.split(),
    )
    df[sampleID] = df['cov_c'] + df['cov_m']
    df = df.drop(['cov_m', 'cov_c'], axis=1)
    return df

def get_dataframe_list_meth(fns, split_level):
    dflist = list()
    for control_fn in fns:
        control_id = Path(control_fn).name.removesuffix('.DM_CpG.bedGraph')
        _df = get_dataframe_meth(control_fn, control_id)
        dflist.append(_df)
    return dflist

def get_dataframe_list_coverage(fns, split_level):
    dflist = list()
    for control_fn in fns:
        control_id = Path(control_fn).name.removesuffix('.DM_CpG.bedGraph')
        _df = get_dataframe_coverage(control_fn, control_id)
        dflist.append(_df)
    return dflist

def number_is_even(number):
    if number % 2 == 0:
        return True
    else:
        return False

### Import and annotate methylation data
annot = pd.read_csv("CG.annot.txt", sep="\t", header=None, names=["chrom", "start", "end", "DMR"], index_col=[0, 1, 2])

# Define DMRs to exclude (only if needed)
dmrs_to_exclude = []

# Get patient methylation values
paths = sorted(glob.glob('raw_calls/patients/*.DM_CpG.bedGraph'))
control_paths = sorted(glob.glob('raw_calls/controls/*.DM_CpG.bedGraph'))
if not paths or not control_paths:
    raise SystemExit('Supply patient and control bedGraph files in the respective raw_calls subdirectories.')
dflist = get_dataframe_list_meth(paths, 1)
pat_meth = pd.concat(dflist, axis=1)

# Annotate and filter patients
pat_meth_annot = pat_meth.join(annot, how='left')
keep_cpgs_patients = pat_meth_annot['DMR'].notna() & ~pat_meth_annot['DMR'].isin(dmrs_to_exclude)
pat_meth_filtered = pat_meth_annot[keep_cpgs_patients].drop(columns=['DMR'])
pat_meth_filtered.join(annot).to_csv('CG_raw_methylation_patients.csv')

# Get control methylation values
dflist = get_dataframe_list_meth(control_paths, 1)
ctrl_meth = pd.concat(dflist, axis=1)

# Annotate and filter controls
ctrl_meth_annot = ctrl_meth.join(annot, how='left')
keep_cpgs_controls = ctrl_meth_annot['DMR'].notna() & ~ctrl_meth_annot['DMR'].isin(dmrs_to_exclude)
ctrl_meth_filtered = ctrl_meth_annot[keep_cpgs_controls].drop(columns=['DMR'])
ctrl_meth_filtered.join(annot).to_csv('CG_raw_methylation_controls.csv')

# Get coverage
cov_pat = get_dataframe_list_coverage(paths, 1)
cov_pat = pd.concat(cov_pat, axis=1).join(annot)
cov_pat = cov_pat.set_index('DMR', append=True)
cov_pat.to_csv('CG_coverage_patients.csv')
cov_ctrl = get_dataframe_list_coverage(control_paths, 1)
cov_ctrl = pd.concat(cov_ctrl, axis=1).join(annot)
cov_ctrl = cov_ctrl.set_index('DMR', append=True)
cov_ctrl.to_csv('CG_coverage_controls.csv')

### Control diagnostics
subprocess.run([sys.executable, "diagnostics.py"], check=True)



# In the study, one control was excluded globally due to aberrant methylation
# at GNAS and KCNQ1. Additional control values were excluded at
# IGF2R:Int2-DMR (n=2), VTRNA2-1:DMR (n=3) and WDR27:Int13-DMR (n=3).
# Study-specific identifiers are omitted. Populate the lists below after
# inspecting control diagnostics for your dataset.

### Control sample quality control
dflist = get_dataframe_list_meth(control_paths, 1)
ctrl_meth = pd.concat(dflist, axis=1)

# Drop controls flagged for global exclusion
controls_to_exclude = []
ctrl_meth = ctrl_meth.drop(columns=controls_to_exclude)

# Annotate and filter
ctrl_meth_annot = ctrl_meth.join(annot, how='left')
keep_cpgs_controls = ctrl_meth_annot['DMR'].notna() & ~ctrl_meth_annot['DMR'].isin(dmrs_to_exclude)
ctrl_meth_filtered = ctrl_meth_annot[keep_cpgs_controls]

# Remove individual samples at specific DMRs
# Define sample removals per DMR
dmr_sample_removals = {
    "IGF2R:Int2-DMR": [],
    "VTRNA2-1:DMR": [],
    "WDR27:Int13-DMR": [],
}

# Apply sample-specific DMR removal
for dmr, samples in dmr_sample_removals.items():
    mask = ctrl_meth_filtered["DMR"] == dmr
    ctrl_meth_filtered.loc[mask, samples] = pd.NA

# Save for downstream use
ctrl_meth_filtered.to_csv("CG_raw_methylation_controls_final.csv")

### Stable CpG filtering on controls data
# Load control methylation matrix (after sample QC)
meth_ctrl = pd.read_csv("CG_raw_methylation_controls_final.csv")
meth_ctrl = meth_ctrl.set_index(['chrom', 'start', 'end', 'DMR'])

# Step 1: Remove CpGs with >20% missingness
missing_fraction = meth_ctrl.isna().sum(axis=1) / meth_ctrl.shape[1]
meth_ctrl = meth_ctrl[missing_fraction <= 0.20]

# Filter by mean methylation
mean_values = meth_ctrl.mean(axis=1)
mean_mask = mean_values.between(35, 65)
meth_ctrl = meth_ctrl[mean_mask]

# Compute per-CpG stdev
cpg_stdev = meth_ctrl.std(axis=1)

# Initialize list to collect retained CpGs
retained_indices = []

# Adaptive stability filtering per DMR
for dmr, group in meth_ctrl.groupby(level='DMR'):
    stdevs = cpg_stdev.loc[group.index]
    min_stdev = stdevs.min()

    # Try factor 2 first
    keep_2 = stdevs[stdevs <= min_stdev * 2]

    # If too few CpGs, retry with 2.5
    if len(keep_2) >= 6:
        retained_indices.extend(keep_2.index)
    else:
        keep_25 = stdevs[stdevs <= min_stdev * 2.5]
        retained_indices.extend(keep_25.index)

# Final filtered DataFrame
filtered_stable = meth_ctrl.loc[retained_indices]

# Save
filtered_stable.to_csv("CG_methylation_controls_filtered_stable.csv")

# Summary
print(f"Retained {filtered_stable.shape[0]} CpGs across {filtered_stable.index.get_level_values('DMR').nunique()} DMRs")
print(filtered_stable.groupby(level="DMR").size())

# Count number of CpGs per DMR that passed filtering
n_cpgs_per_dmr = filtered_stable.groupby(level='DMR').size()

# Identify DMRs to keep and to drop
valid_dmrs = n_cpgs_per_dmr[n_cpgs_per_dmr >= 5].index
dropped_dmrs = n_cpgs_per_dmr[n_cpgs_per_dmr < 5]

# Filter the dataset to only include DMRs with >=5 CpGs
filtered_final = filtered_stable.loc[filtered_stable.index.get_level_values('DMR').isin(valid_dmrs)]

# Export updated filtered controls
filtered_final.to_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv")

### Filter patient CpGs
# Load filtered control CpGs
controls_filtered = pd.read_csv("CG_methylation_controls_filtered_stable_min5cpgs.csv")
controls_filtered = controls_filtered.set_index(['chrom', 'start', 'end', 'DMR'])
kept_cpgs = set(controls_filtered.index)

# Load patient data
patients_raw = pd.read_csv("CG_raw_methylation_patients.csv", index_col=[0, 1, 2])
patients_raw = patients_raw.set_index('DMR', append=True)

# Filter patients using kept CpGs from controls
patients_filtered = patients_raw.loc[patients_raw.index.isin(kept_cpgs)]

# Save
patients_filtered.to_csv("CG_methylation_patients_filtered.csv")

### Patient data diagnostics
subprocess.run([sys.executable, "plot_patient.py"], check=True)


### Patient variability filtering
# Load filtered patient methylation data
patients_df = pd.read_csv("CG_methylation_patients_filtered.csv",index_col=[0, 1, 2, 3])

# Compute stdev across CpGs per DMR for each patient
dmr_patient_stdev = (
    patients_df
    .groupby(level="DMR")
    .apply(lambda dmr_df: dmr_df.droplevel("DMR").std(axis=0))
    .rename_axis(index="DMR", columns="patient")
)

# Save to CSV
dmr_patient_stdev.to_csv("per_patient_variability_per_dmr.csv")

# Define high-variability threshold
threshold = 10

# Count how many DMRs per patient exceed this threshold
high_var_counts = (dmr_patient_stdev > threshold).sum(axis=0)

# Exclude patients with high variability in more than 10 DMRs
to_exclude = high_var_counts[high_var_counts > 10].index.tolist()

print(f"Patients to exclude (>{threshold}% stdev in >10 DMRs):", to_exclude)

# Filter patient matrix
patients_df_filtered = patients_df.drop(columns=to_exclude)

# Save filtered patient matrix
patients_df_filtered.to_csv(
    "CG_methylation_patients_filtered_min5cpgs_varfilter.csv"
)

### Normalization and comparison plots
subprocess.run([sys.executable, "plot_patients_uncorrected_corrected.py"], check=True)


### Calculate z-scores and classify DMRs
subprocess.run([sys.executable, "zscore.py"], check=True)
