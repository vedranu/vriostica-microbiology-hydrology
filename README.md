# vriostica-microbiology-hydrology

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24987566.svg)](https://doi.org/10.5281/zenodo.24987566)

Data and fully reproducible analysis for the manuscript

> **Seasonal and hydrological patterns of faecal indicator bacteria and heterotrophic plate counts in a karst drinking-water spring in Bosnia and Herzegovina**
> Bubalo M., Uroš V., Jelić M., Frece J., Repić I., Frece N., Primorac J., Vasilj V. Submitted to *Applied Microbiology* (MDPI), 2026.

This repository is the research record for the paper. It contains the original laboratory and hydrological workbooks, the cleaned dataset with a data dictionary, every script that turns the raw data into the tables, figures and numbers quoted in the manuscript, and the outputs themselves.

## What the analysis does
Thirty-six monthly raw-water samples (2017-2019) of the Vrioštica karst spring (Ljubuški, Bosnia and Herzegovina) were analysed for total coliforms, *Escherichia coli*, intestinal enterococci, spores of sulphite-reducing clostridia and heterotrophic plate counts (HPC) at 22 °C and 37 °C. The scripts compute detection and exceedance statistics, seasonal and November-December comparisons, comparisons by discharge tercile, Spearman correlations with discharge, turbidity and physico-chemical variables, negative-binomial models for counts, logistic regression and ROC analysis for the detection of enterococci, and a set of sensitivity analyses (leave-one-out, influence of the November 2017 sample, censored turbidity, an additional sample of 28 November 2018, bootstrap and exact confidence intervals).

In the data files the column `FS` holds intestinal enterococci (labelled faecal streptococci in the original workbooks) and `CP` holds spores of sulphite-reducing clostridia (labelled *Clostridium perfringens* in the original workbooks).

## Repository layout
```
data/raw/            original Excel workbooks exactly as received (see docs/DATA_PROVENANCE.md)
data/processed/      vriostica_tidy.csv (36 samples x 31 columns), data_dictionary.csv, censored_values.csv
scripts/
  00_exploratory_analysis.py   first exploratory pass (kept for the record; not needed to reproduce the paper)
  01_prepare_data.py           raw workbooks -> tidy CSV + data dictionary + censoring log
  02_analysis.py               main statistics, tables (CSV/JSON) and figures (PNG, 600 dpi) -> outputs/
  05_sensitivity.py            robustness and sensitivity analyses -> outputs/sensitivity.json, table6, fig6, fig7
outputs/             tables, results.json, sensitivity.json, figures, analysis_log.txt
docs/                DATA_PROVENANCE.md (origin, cleaning decisions), METHODS.md (statistical protocol, laboratory methods)
run_all.sh / run_all.bat   one-command reproduction
requirements.txt, CITATION.cff, LICENSE, CHANGELOG.md
```
Script numbers 03, 04 and 06 are used locally to typeset the manuscript and are not part of the public repository while the paper is under review.

## Reproducing everything
```bash
python -m venv .venv && source .venv/bin/activate      # optional
pip install -r requirements.txt
bash run_all.sh            # or run_all.bat on Windows
```
Random elements are seeded, so the outputs are reproducible on the same package versions. Differences in the last decimal may appear with other versions of SciPy or statsmodels.

Software used to generate the committed outputs: Python 3.11, pandas 3.0.2, numpy 2.4.4, scipy 1.17.1, statsmodels 0.15.0, scikit-learn 1.8.0, matplotlib 3.10.9, openpyxl 3.1.5.

## Mapping of outputs to the manuscript
| File | Used as | Content |
|---|---|---|
| `outputs/table1_micro_desc.csv` | Table 1 | median, IQR, geometric mean, maximum, detection, exceedance, yearly and seasonal medians with tests |
| `outputs/sensitivity.json` (`novdec_samples`, `extra_28Nov2018`, `novdec`) | Table 2, Section 3.2 | November and December samples, the additional sample of 28 November 2018, contrasts with and without November 2017 |
| `outputs/table3_spearman_env.csv` | Table 3 | Spearman correlations and p values with Q, change in Q, turbidity, T, EC, PI, NO3, DO |
| `outputs/table6_irr_full_models.csv` | Table 4 | incidence rate ratios with 95 % CI for the full negative-binomial models, all samples and without November 2017 |
| `outputs/table4_negbin.json` | Section 3.4 | coefficients, p values and AIC of the nested negative-binomial models |
| `outputs/table5_logistic.csv` | Section 3.5 | logistic regression: odds ratios, p values, AUC |
| `outputs/results.json`, `outputs/sensitivity.json` | text | all other numbers quoted in the text |
| `outputs/fig1_micro_timeseries.png` | Figure 1 | monthly time series |
| `outputs/fig5_heatmap.png` | Figure 2 | month by year matrices |
| `outputs/fig7_terciles_box.png` | Figure 3 | indicators by discharge tercile |
| `outputs/fig3_scatter.png` | Figure 4 | indicators versus discharge and turbidity |
| `outputs/fig6_influence.png` | Figure 5 | leave-one-out analysis of the total coliform model |
| `outputs/fig4_roc.png` | Figure 6 | ROC curves |
| `outputs/table2_by_regime.csv`, `outputs/fig2_regime_box.png` | not used | grouping by Ward clusters from an earlier version, kept for the record |

`outputs/results.json` also contains an exploratory CCME water quality index calculation that is not used in the manuscript.

## Data
The tidy dataset is `data/processed/vriostica_tidy.csv`; each column is described in `data/processed/data_dictionary.csv`. Values below the limit of quantification are listed in `data/processed/censored_values.csv`. See `docs/DATA_PROVENANCE.md` for origin, cleaning decisions and known issues, and `docs/METHODS.md` for the statistical protocol.

## How to cite
This repository is archived on Zenodo: https://doi.org/10.5281/zenodo.24987566 (version 1.0.0). See `CITATION.cff`. Please also cite the doctoral dissertation from which the data originate: Bubalo, M. (2025). *Učinak interakcije hidroloških prilika i antropogenih utjecaja na kakvoću voda u slivu rijeke Trebižat*. University of Mostar.

## Licence
Code: MIT. Data: CC BY 4.0. Hydrological data courtesy of Agencija za vodno područje Jadranskog mora, Mostar.

## Contact
Vedran Uroš - vuros@veleknin.hr - ORCID 0009-0007-6568-0827
