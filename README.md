# ImprintCap methylation analysis

Python scripts for the analysis of differentially methylated regions (DMRs) in ImprintCap CpG methylation data. This repository contains code only; no patient data, sample-label mappings, or study-specific control identifiers are distributed.

## Requirements

Python 3.10 or later. Install the dependencies in a virtual environment:

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

## Input preparation

Supply the following locally, from the repository root. Do not commit any sample-level files or identifiers.

- `CG.annot.txt`: tab-separated, no header, with four columns: chromosome, start, end, DMR name. Coordinates must match the methylation calls.
- `raw_calls/patients/`: one `<local_sample_id>.DM_CpG.bedGraph` per patient to be analysed. Use only the study samples intended for analysis.
- `raw_calls/controls/`: same format for reference samples. Use unique local pseudonyms for file names, with no patient-identifying information. The files should have one header line followed by six tab-separated columns: chromosome, start, end, methylation percentage (0–100), methylated read count, unmethylated read count.
- `control_qc.json`: private local control QC configuration. Copy `control_qc.example.json` to `control_qc.json`, then fill in the control IDs for global exclusion and DMR-specific exclusion (without the filename suffix). The empty lists are examples, not the exclusion configuration used in the published cohort. For the study, one control was excluded globally because of aberrant GNAS and KCNQ1 methylation, and additional control values were excluded at IGF2R:Int2-DMR (n=2), VTRNA2-1:DMR (n=3) and WDR27:Int13-DMR (n=3). Populate the lists from the locally retained study QC records; do not upload them. A control already excluded globally should not be listed again under a DMR.

Input methylation values are precomputed; generation of methylation calls from sequencing reads is not included. The study DMR annotation and underlying data must be supplied separately.

## Run

From the repository root:

```bash
python MLID.py
python plot_controls.py  # optional, after the main pipeline
```

`MLID.py` runs the main steps and invokes the other analysis scripts. Use a fresh working directory or remove old generated outputs before analysing a new dataset. Outputs are local only and should not be shared publicly without review.

| Script | Purpose |
| --- | --- |
| `MLID.py` | Input loading, control QC, CpG filtering, patient variability filtering, orchestration |
| `diagnostics.py` | Raw control methylation diagnostics |
| `plot_patient.py` | Patient methylation profiles before shift correction |
| `plot_patients_uncorrected_corrected.py` | Paired methylation profiles before and after shift correction |
| `zscore.py` | Patient correction, CpG Z-scores, DMR means and classification |
| `plot_controls.py` | Reference methylation profiles at retained CpGs |

## Analysis and reproducibility

- Reference CpGs: at most 20% missingness, mean methylation 35–65%, adaptive within-DMR SD filtering (2× minimum SD, relaxed to 2.5× if fewer than six CpGs remain), and at least five retained CpGs per DMR.
- Patient QC: exclusion if within-DMR CpG methylation SD exceeds 10 percentage points in more than ten DMRs.
- Patient shift: median CpG-wise difference from controls using DMRs with mean patient methylation 40–60%; fallback is median-centering to 50% if fewer than five such DMRs are available, unless more than half of available CpGs are outside 15–85%.
- Reference statistics: exclude the single most extreme control value per CpG (largest absolute deviation from the median); at least four non-missing values are needed before trimming. DMR-level Z-scores are means of CpG-level Z-scores, not Z-scores of DMR-level means.
- `tables/z_matrix.csv` contains the mean DMR Z-scores; `tables/patients_methylation_per_dmr_uncorrected.csv` contains raw DMR means; `tables/patients_methylation_per_dmr_centered.csv` contains corrected DMR means re-centered relative to the reference mean; and `tables/per_sample_dmr_classification_combined.csv` contains classifications. Plotting scripts may include patients subsequently excluded by the patient variability filter.

The original study-specific sample selection and plot/analysis label mappings are not distributed. Select the corresponding patients locally before running and use the matching private control QC configuration to reproduce the study cohort. The code does not impose a minimum of 20 reference samples.

## Scope

This repository covers the ImprintCap scripts supplied in the supplementary code and the additional control plot script. The separately described 450K/EPIC array analysis is not included in this version.

## Data privacy

Keep all methylation calls, sample identifiers and linking metadata, QC configurations, and sample-level intermediate/final results outside version control. The supplied ignore rules are a safeguard, not a substitute for checking staged files before committing.
