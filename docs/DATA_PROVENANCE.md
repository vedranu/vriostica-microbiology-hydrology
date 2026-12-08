# Data provenance

## Origin
All measurements were made within the doctoral research of Marijana Bubalo (University of Mostar, Faculty of Agriculture and Food Technology; dissertation defended 18 June 2025, *Učinak interakcije hidroloških prilika i antropogenih utjecaja na kakvoću voda u slivu rijeke Trebižat*). Water samples were taken monthly at the Vrioštica spring intake (JP „Parkovi" d.o.o. Ljubuški) from January 2017 to December 2019; physico-chemical and microbiological analyses were performed in the laboratory according to the ISO/EN methods listed in chapter 4.2.4 of the dissertation. Mean monthly discharge and stage at the Klobuk and Humac gauging stations were supplied by the Agencija za vodno područje Jadranskog mora, Mostar.

## Raw files (data/raw/, exactly as received on 18 Sep 2026)
| File | Content | Used by |
|---|---|---|
| `Doktorski Marijana Bubalo - tablice za statistiku.xlsx` | master table: 36 samples (V1-17 … V12-19) × 24 parameters, sheet List2 = legend | `01_prepare_data.py` (primary source) |
| `2017-vodostaj_protok.xlsx`, `2018-vodostaj_protok.xlsx`, `2019 - vodostaj_protok.xlsx` | sampling dates, mean monthly stage (cm) and discharge (m³/s) at Klobuk and Humac | `01_prepare_data.py` (dates, stage) |
| `Obrada_Izvor Vrioštice_20xx_s grafom_Doktorski-Lana.xlsx` | yearly laboratory reports incl. MDK (parametric values), plus SPSS descriptive statistics | cross-check only |
| `protok_usporedba.xlsx`, `vodostaj_usporedba.xlsx` | discharge/stage pivoted by year | cross-check only |
| `korelacije za sve tri godine.xlsx` | SPSS Pearson correlation matrices per year (as used in the dissertation) | not used (superseded by Spearman/FDR analysis) |

Not included: the dissertation PDF (179 pp., copyright of the author/University of Mostar) and the STATISTICA workbook `ANOVAMarijaBubalo.stw` (ANOVA/Duncan tests by year, superseded here).

## Cleaning decisions (all implemented in `scripts/01_prepare_data.py`, logged in `data/processed/censored_values.csv`)
- 47 cells reported as "<LOQ" (5 × turbidity 2017, 31 × ammonium, 11 × orthophosphate) replaced by LOQ/2. Ammonium has a different LOQ in 2017 (0.005 mg/L) than in 2018–2019 (0.039 mg/L) and is therefore not used in the statistics. Orthophosphate (2018–2019) and anionic detergents (2019) are incomplete and not used.
- "-" = not analysed → missing.
- November 2018 was sampled twice (4 and 28 Nov). The master table carries the 4 Nov 2018 sample as V11-18 (all its values, including discharge 35.6/29.1 m³/s, match the 4 Nov column of the yearly workbook, which notes "uzeti u obradu 04.11.2018."); the 28 Nov 2018 sample is not used. The stage workbook lists only 28 Nov, so the stage for V11-18 is missing.
- Typo in the raw sheet: the V12-19 sampling date "18.12.2018." is 18 Dec 2019.
- Known discrepancy: April 2018 Ca hardness is 230 mg/L CaCO₃ in the master table (used here) but 57.25 in Appendix 50 of the dissertation.
- The 2018 stage sheet header reads "protok" but contains stage values (cm); treated as stage.

## Checks
`01_prepare_data.py` output was verified to be numerically identical (max |Δ| = 0) to the first working tidy file used for the exploratory analysis.
