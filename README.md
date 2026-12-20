# Cervical endurance systematic review: analysis files

This repository contains the aggregate data and scripts used for the quantitative analyses and figures in the systematic review:

*Cervical Flexor and Extensor Endurance in Adults With Nonspecific Neck Pain: A Systematic Review of Between-Group Differences and Associations With Pain and Disability.*

The review was registered on the Open Science Framework (OSF): https://osf.io/vfn6c/ (DOI: 10.17605/OSF.IO/VFN6C).

## Files

- `data/` contains the reduced analysis tables in CSV format.
- `Cervical_Endurance_Analysis.R` recalculates study-level effects and runs the random-effects analyses using base R.
- `generate_matplotlib_figures.py` generates the review figures from the analysis data and the output tables produced by the R script.
- `requirements.txt` lists the Python packages used by the figure script.

The public data files are limited to information needed to reproduce the quantitative analyses and figures. The full screening log, full-text articles, detailed extraction notes, and outcomes not used in the analyses are not included.

## Reproducing the analyses

Run the commands below from the repository root.

### R analysis

Install R, then run:

```bash
Rscript Cervical_Endurance_Analysis.R data
```

The script creates `Cervical_Endurance_R_Results/`, containing recalculated model inputs, pooled results, study-level effects, leave-one-out results, session information, and R-generated figures.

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
- `Study_effects.csv`: assignments linking reports to analyses. Study effects and sampling variances are recalculated by the R script.
- `Bias_overview.csv`: report-level judgements for the JBI analytical cross-sectional checklist. No overall quality score is calculated.

Report identifiers refer to publications. More than one report can originate from the same participant cohort; report counts should therefore not be treated as counts of independent studies. FT051 and FT060 are two reports from one cohort.
