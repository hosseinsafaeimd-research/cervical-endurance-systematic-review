# Cervical endurance systematic review: analysis files

This repository contains the reduced aggregate data and scripts used to reproduce the quantitative analyses and figures in:

*Cervical Flexor and Extensor Endurance in Adults With Nonspecific Neck Pain: A Systematic Review of Between-Group Differences and Associations With Pain and Disability.*

The review was registered on the Open Science Framework (OSF): https://osf.io/vfn6c/ (DOI: 10.17605/OSF.IO/VFN6C).

## Repository contents

- `data/` contains reduced CSV tables needed to reconstruct and check the quantitative analyses.
- `Cervical_Endurance_Analysis.R` recalculates study-level effects and random-effects models using base R.
- `generate_matplotlib_figures.py` generates the review figures from the public data and the R output tables.
- `requirements.txt` lists the Python packages used by the figure script.

The public data are limited to aggregate information needed for quantitative reproducibility and report-level risk-of-bias summaries. The full Excel evidence workbook is not included. In particular, screening logs, eligibility decisions, detailed extraction notes, citation-tracing records, bibliography management fields, and outcomes not used in the quantitative analyses are not published in this repository.

## Reproducing the analyses

Run the commands below from the repository root.

### R analysis

Install R, then run:

```bash
Rscript Cervical_Endurance_Analysis.R data
```

The script uses base R only. It creates `Cervical_Endurance_R_Results/`, containing recalculated model inputs, pooled results, study-level effects, leave-one-out results, validation checks, session information, and R-generated figures. The validation checks compare recalculated outputs with the archived reference tables in `data/`.

### Figures

Install the Python dependencies:

```bash
python -m pip install -r requirements.txt
```

Then run:

```bash
python generate_matplotlib_figures.py
```

The Python script uses the CSV files in `data/` and the result tables created by the R script. It saves figure files in `Figures/` and copies them to `Cervical_Endurance_R_Results/figures/`.

## Data files

- `Group_model_inputs.csv`: aggregate group data by report and measurement protocol. Separate rows may represent participant strata or alternative denominator scenarios.
- `Correlation_model_inputs.csv`: reported correlation coefficients, sample sizes, coefficient types, and links to the analyses using each component.
- `Study_effects.csv`: report-to-analysis assignments, study-level effects, variances, confidence intervals, and weights. The R script recalculates these values from the group and correlation inputs.
- `Bias_overview.csv`: report-level judgements for the JBI analytical cross-sectional checklist. No overall quality score is calculated.
- `Pooled_results_reference.csv`: archived pooled model estimates used to check the recalculated results.
- `Leave_one_out_reference.csv`: archived leave-one-out estimates used for the same validation purpose.

Report identifiers refer to publications. More than one report can originate from the same participant cohort; report counts should therefore not be treated as counts of independent studies. FT051 and FT060 are two reports from one cohort.