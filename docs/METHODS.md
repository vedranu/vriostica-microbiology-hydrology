# Statistical protocol

1. **Parametric values** (Rulebook BiH 40/10 = Directive (EU) 2020/2184 for FIB): 0 CFU/100 mL for total coliforms, *E. coli*, enterococci; 20 CFU/mL (37 °C) and 100 CFU/mL (22 °C) for colony counts.
2. **Derived predictors**: lQ = log10 Q_K; lTurb = log10 max(Turb, 0.01); ΔQ = Q_K(t) − Q_K(t−1); rising = ΔQ > 0; season: wet = November-April, dry = May-October; hydrological regime = Ward clusters (k = 3) on the standardised 12-variable physico-chemical matrix (not used in the final manuscript, kept for the record).
3. **Group tests**: Mann–Whitney U (wet/dry; Nov–Dec vs other months; turbidity > 1 NTU vs ≤ 1 NTU), Kruskal–Wallis (years; regimes), Fisher exact test (FS detection Nov–Dec vs rest); Benjamini–Hochberg FDR within families.
4. **Count models**: `statsmodels` NegativeBinomial (log link, NB2 dispersion α) with the four nested formulas `y ~ lQ`, `y ~ lTurb`, `y ~ lQ + lTurb`, `y ~ lQ + lTurb + C(season)`; compared by AIC.
5. **Detection models**: `statsmodels` Logit for FS > 0, *E. coli* > 10 CFU/100 mL, TC > 100 CFU/100 mL with single predictors lQ, lTurb, rising; AUC from `sklearn.metrics.roc_auc_score`; Youden threshold = argmax(sensitivity − (1 − specificity)) on the ROC curve.
6. Geometric means computed as exp(mean(ln(x + 1))) − 1.

Implementation: see `scripts/02_analysis.py` (each block is labelled with the table/figure it produces). Multiple-testing correction uses `statsmodels.stats.multitest.multipletests(method='fdr_bh')`. Non-parametric tests use SciPy defaults (two-sided; Mann–Whitney with continuity correction and asymptotic p for n > 8).


## Addendum (v0.3.0): laboratory methods and sensitivity analyses

Laboratory methods as described in the dissertation (sections 4.2.1 and 4.2.4.15-4.2.4.18): sampling according to ISO 5667-11 and ISO 19458, transport in a cool box, analysis within 6 h; E. coli and total coliforms BAS EN ISO 9308-1:2015 (CCA, 36 +/- 2 °C, 21-24 h, oxidase confirmation); intestinal enterococci BAS ISO 7899-2:2003 (Slanetz and Bartley agar 36 +/- 2 °C, 44 +/- 4 h; confirmation on bile-aesculin-azide agar 44 °C, 2 h); spores of sulphite-reducing anaerobes ISO 6461-2 (heating 75 °C 15 min, 0.2 µm filter, sulphite-iron agar 37 °C); colony counts BAS EN ISO 6222:2003 (pour plate, undiluted and diluted, duplicates; incubation at 37 °C and at 20-22 °C); turbidity BAS EN ISO 7027, Aqualytic AL250T-IR.

The additional sample of 28 November 2018 (Q 76.8 m3/s, turbidity 4.9 NTU, total coliforms 2400, E. coli 59, enterococci 75 CFU/100 mL, colony counts 160 and 140 CFU/mL) is transcribed in scripts/05_sensitivity.py from the 2018 yearly workbook and is used only in the n = 37 sensitivity analysis.
