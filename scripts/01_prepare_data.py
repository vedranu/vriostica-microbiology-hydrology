"""
01_prepare_data.py
------------------
Builds the tidy analysis dataset from the original laboratory/hydrological workbooks.

Input  (data/raw/):
  Doktorski Marijana Bubalo - tablice za statistiku.xlsx   sheet "List1": 36 rows (V1-17 ... V12-19) x 24 parameters
  2017-vodostaj_protok.xlsx, 2018-vodostaj_protok.xlsx, 2019 - vodostaj_protok.xlsx  (monthly stage/discharge, Klobuk & Humac)
Output (data/processed/):
  vriostica_tidy.csv        36 samples x 24 parameters + id, year, month, season, sampling_date, stage_Klobuk_cm, stage_Humac_cm
  data_dictionary.csv       one row per column: name, description, unit, source, censoring/notes
  censored_values.csv       list of every "<LOQ" cell in the raw workbook and the value substituted

Rules applied (documented in the manuscripts, section "Statistical analysis"):
  * values reported as "<x" (below limit of quantification) are replaced by x/2 (Helsel, 2012)
  * "-" (not analysed) becomes NaN
  * November 2018 was sampled twice (4 Nov and 28 Nov). The 36-sample master table uses the 4 Nov 2018 sample as V11-18
    (its physico-chemical, microbiological and discharge values match the 4 Nov column of the yearly workbook, as noted there:
    "uzeti u obradu 04.11.2018."); the 28 Nov 2018 sample is therefore NOT used. Because the stage/discharge workbook lists
    only 28 Nov 2018, the stage for V11-18 is set to missing (discharge for 4 Nov comes from the master table).
  * the sampling date of V12-19 is written "18.12.2018." in the raw sheet; this is a typo for 18.12.2019 and is corrected here
"""
import re, sys
from pathlib import Path
import numpy as np, pandas as pd, openpyxl

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"; PRO = ROOT / "data" / "processed"; PRO.mkdir(parents=True, exist_ok=True)

# ---------- 1. main table ----------
wb = openpyxl.load_workbook(RAW / "Doktorski Marijana Bubalo - tablice za statistiku.xlsx", data_only=True)
rows = list(wb["List1"].iter_rows(values_only=True))
hdr = list(rows[0][1:25]); data = [[r[0]] + list(r[1:25]) for r in rows[1:37]]
raw = pd.DataFrame(data, columns=["id"] + hdr)

short = {"Temperatura":"T","Mutnoća":"Turb","Elektrovodljivost":"EC","pH":"pH","Utrošak KMnO₄":"KMnO4","Amonijak":"NH3",
         "Nitrati":"NO3","Kloridi":"Cl","Ca tvrdoća":"CaH","Mg tvrdoća":"MgH","Ukupna tvrdoća":"TH","Sulfati":"SO4",
         "Koliformne bakterije":"TC","E.Coli":"EC_coli","Streptococcus faecalis":"FS","Clostridium Perfigens":"CP",
         "Broj kolonija na 37°C":"HPC37","Broj kolonija na 22°C":"HPC22","Orto fosfor":"PO4","Deterdženti":"Det",
         "Protok Klobuk":"Q_K","Protok Humac":"Q_H","Kisik":"DO","Zasićenost kisikom":"DOsat"}
censored = []
def num(v, col, sid):
    if v is None or v == "-": return np.nan
    if isinstance(v, str):
        m = re.match(r"<\s*([\d,\.]+)", v)
        if m:
            loq = float(m.group(1).replace(",", ".")); censored.append(dict(id=sid, parameter=short[col], raw=v, LOQ=loq, substituted=loq/2)); return loq/2
        return float(v.replace(",", ".").replace(" ", ""))
    return float(v)
df = pd.DataFrame({"id": raw.id})
for c in hdr: df[short[c]] = [num(v, c, s) for v, s in zip(raw[c], raw.id)]
df["year"] = df.id.str.extract(r"-(\d\d)$").astype(int) + 2000
df["month"] = df.id.str.extract(r"V(\d+)-").astype(int)
df["season"] = np.where(df.month.isin([11, 12, 1, 2, 3, 4]), "wet", "dry")

# ---------- 2. sampling dates and stage from the yearly workbooks ----------
dates = {}; stage = {}
for y, fn in ((2017, "2017-vodostaj_protok.xlsx"), (2018, "2018-vodostaj_protok.xlsx"), (2019, "2019 - vodostaj_protok.xlsx")):
    w = openpyxl.load_workbook(RAW / fn, data_only=True)
    ws = [s for s in w.worksheets if s.title.strip().lower() == "vodostaj"][0]
    for r in ws.iter_rows(min_row=3, values_only=True):
        if r[0] is None: continue
        d = str(r[0]).strip().rstrip("."); dd, mm = d.split(".")[:2]
        m = int(mm); dates[(y, m)] = f"{y}-{m:02d}-{int(dd):02d}"; stage[(y, m)] = (r[1], r[2])
dates[(2018, 11)] = "2018-11-04"; stage[(2018, 11)] = (np.nan, np.nan)   # see docstring: V11-18 = 4 Nov 2018, no stage record
df["sampling_date"] = [dates.get((y, m)) for y, m in zip(df.year, df.month)]
df["stage_Klobuk_cm"] = [stage.get((y, m), (np.nan, np.nan))[0] for y, m in zip(df.year, df.month)]
df["stage_Humac_cm"] = [stage.get((y, m), (np.nan, np.nan))[1] for y, m in zip(df.year, df.month)]
df = df.sort_values(["year", "month"]).reset_index(drop=True)
df.to_csv(PRO / "vriostica_tidy.csv", index=False)
pd.DataFrame(censored).to_csv(PRO / "censored_values.csv", index=False)

# ---------- 3. data dictionary ----------
dd = [
 ("id","Sample identifier V<month>-<yy>","-","tablice za statistiku","-"),
 ("sampling_date","Date of sampling","ISO date","yearly vodostaj_protok workbooks; V11-18 = 2018-11-04 (master table)","V12-19 corrected from 18.12.2018 to 2019-12-18"),
 ("year","Year of sampling","-","derived",""),("month","Month of sampling (1-12)","-","derived",""),
 ("season","Hydrological season: wet = Nov-Apr, dry = May-Oct","-","derived","a priori definition used in both papers"),
 ("T","Water temperature (field)","°C","laboratory report",""),
 ("DO","Dissolved oxygen (field)","mg/L O2","laboratory report","'Kisik-teren' in 2019 sheet"),
 ("DOsat","Oxygen saturation","%","laboratory report",""),
 ("Turb","Turbidity (nephelometric)","NTU","laboratory report","5 values '<0,01' in 2017 -> 0.005"),
 ("EC","Electrical conductivity at 20 °C","µS/cm","laboratory report",""),
 ("pH","pH","-","laboratory report",""),
 ("KMnO4","Permanganate index (KMnO4 consumption)","mg O2/L","laboratory report",""),
 ("NH3","Ammonium/ammonia","mg/L","laboratory report","LOQ 0.005 (2017) vs 0.039 (2018-19); 31/36 censored -> not analysed statistically"),
 ("NO3","Nitrate","mg/L NO3","laboratory report",""),("Cl","Chloride","mg/L","laboratory report",""),
 ("CaH","Calcium hardness","mg/L CaCO3","laboratory report","Ca (mmol/L) = CaH/100.09"),
 ("MgH","Magnesium hardness","mg/L CaCO3","laboratory report","Mg (mmol/L) = MgH/100.09"),
 ("TH","Total hardness","mg/L CaCO3","laboratory report",""),
 ("SO4","Sulphate","mg/L","laboratory report","SO4 (mmol/L) = SO4/96.06"),
 ("TC","Total coliforms","CFU/100 mL","laboratory report",""),("EC_coli","Escherichia coli","CFU/100 mL","laboratory report",""),
 ("FS","Faecal streptococci (intestinal enterococci)","CFU/100 mL","laboratory report",""),
 ("CP","Clostridium perfringens (sulphite-reducing anaerobes)","CFU/100 mL","laboratory report","always 0"),
 ("HPC37","Colony count at 37 °C","CFU/mL","laboratory report",""),("HPC22","Colony count at 22 °C","CFU/mL","laboratory report","'10 000' -> 10000"),
 ("PO4","Orthophosphate","mg/L P","laboratory report","2018-2019 only; not used"),
 ("Det","Anionic detergents","µg/L","laboratory report","2019 only (11 values); not used"),
 ("Q_K","Mean monthly discharge, Trebižat (Mlade) at Klobuk","m3/s","Agencija za vodno područje Jadranskog mora",""),
 ("Q_H","Mean monthly discharge, Trebižat at Humac","m3/s","Agencija za vodno područje Jadranskog mora",""),
 ("stage_Klobuk_cm","Mean monthly stage at Klobuk","cm","yearly vodostaj_protok workbooks","2018 sheet header mislabelled 'protok'; missing for V11-18 (4 Nov 2018 not in stage file)"),
 ("stage_Humac_cm","Mean monthly stage at Humac","cm","yearly vodostaj_protok workbooks",""),
]
pd.DataFrame(dd, columns=["column","description","unit","source","notes"]).to_csv(PRO / "data_dictionary.csv", index=False)
print(f"wrote {PRO/'vriostica_tidy.csv'}: {df.shape[0]} rows x {df.shape[1]} cols; {len(censored)} censored cells")
