import openpyxl, pandas as pd, numpy as np, re, warnings
from scipy import stats
warnings.filterwarnings("ignore")
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
U=str(ROOT/"data"/"raw")+"/"
wb=openpyxl.load_workbook(U+"Doktorski Marijana Bubalo - tablice za statistiku.xlsx",data_only=True)
ws=wb["List1"]
rows=list(ws.iter_rows(values_only=True))
hdr=[h for h in rows[0][1:25]]
data=[]
for r in rows[1:37]:
    data.append([r[0]]+list(r[1:25]))
df=pd.DataFrame(data,columns=["id"]+hdr)
df["year"]=df["id"].str.extract(r"-(\d\d)$").astype(int)+2000
df["month"]=df["id"].str.extract(r"V(\d+)-").astype(int)
def num(v):
    if v is None or v=="-": return np.nan
    if isinstance(v,str):
        m=re.match(r"<\s*([\d,\.]+)",v)
        if m: return float(m.group(1).replace(",","."))/2  # half LOD
        try: return float(v.replace(",","."))
        except: return np.nan
    return float(v)
short={"Temperatura":"T","Mutnoća":"Turb","Elektrovodljivost":"EC","pH":"pH","Utrošak KMnO₄":"KMnO4","Amonijak":"NH3","Nitrati":"NO3","Kloridi":"Cl","Ca tvrdoća":"CaH","Mg tvrdoća":"MgH","Ukupna tvrdoća":"TH","Sulfati":"SO4","Koliformne bakterije":"TC","E.Coli":"EC_coli","Streptococcus faecalis":"FS","Clostridium Perfigens":"CP","Broj kolonija na 37°C":"HPC37","Broj kolonija na 22°C":"HPC22","Orto fosfor":"PO4","Deterdženti":"Det","Protok Klobuk":"Q_K","Protok Humac":"Q_H","Kisik":"DO","Zasićenost kisikom":"DOsat"}
for c in hdr: df[c]=df[c].map(num)
df=df.rename(columns=short)
df["season"]=np.where(df.month.isin([11,12,1,2,3,4]),"wet","dry")
# (first exploratory pass, 18 Sep 2026; superseded by 01_prepare_data.py + 02_analysis.py)
print(df.describe().T[["count","mean","50%","min","max"]].round(2))

vars_=["T","Turb","EC","pH","KMnO4","NO3","Cl","CaH","MgH","TH","SO4","TC","EC_coli","FS","HPC37","HPC22","DO","DOsat","Q_K","Q_H"]
print("\n=== Spearman vs Q_Klobuk (n=36) ===")
for v in vars_:
    r,p=stats.spearmanr(df[v],df["Q_K"],nan_policy="omit")
    print(f"{v:8s} rho={r:6.2f} p={p:.4f}")

print("\n=== Kruskal-Wallis by year ===")
for v in vars_:
    g=[df[df.year==y][v].dropna() for y in (2017,2018,2019)]
    h,p=stats.kruskal(*g)
    print(f"{v:8s} H={h:5.2f} p={p:.4f}  medians={[round(x.median(),2) for x in g]}")

print("\n=== Mann-Whitney wet vs dry ===")
for v in vars_:
    a=df[df.season=="wet"][v].dropna(); b=df[df.season=="dry"][v].dropna()
    u,p=stats.mannwhitneyu(a,b)
    print(f"{v:8s} p={p:.4f}  med wet={a.median():.2f} dry={b.median():.2f}")

print("\n=== C-Q power law log C = a + b log Q (Klobuk) ===")
for v in ["EC","SO4","CaH","MgH","TH","NO3","Cl","Turb","TC","EC_coli","FS","HPC37","HPC22","KMnO4"]:
    d=df[[v,"Q_K"]].dropna(); d=d[d[v]>0]
    sl,ic,r,p,se=stats.linregress(np.log10(d.Q_K),np.log10(d[v]))
    print(f"{v:8s} b={sl:6.3f} ±{se:.3f} R2={r**2:.2f} p={p:.4f}  CV_C/CV_Q={(d[v].std()/d[v].mean())/(d.Q_K.std()/d.Q_K.mean()):.2f}")

print("\n=== Gypsum signature: SO4 vs Ca (molar) ===")
Ca_mmol=df.CaH/100.09  # mg CaCO3 -> mmol
SO4_mmol=df.SO4/96.06
sl,ic,r,p,se=stats.linregress(SO4_mmol,Ca_mmol)
print(f"Ca = {ic:.2f} + {sl:.2f}*SO4 (mmol), R2={r**2:.2f}, p={p:.2e}")
sl,ic,r,p,se=stats.linregress(df.SO4,df.EC); print(f"EC vs SO4 R2={r**2:.2f}")
sl,ic,r,p,se=stats.linregress(df.TH,df.EC); print(f"EC vs TH R2={r**2:.2f}")

print("\n=== Klobuk vs Humac ===")
d=df[["Q_K","Q_H","year","month"]].dropna()
d["gain"]=d.Q_H-d.Q_K
print(stats.wilcoxon(d.Q_K,d.Q_H))
print("gain by Q class: low(Q_K<10):",d[d.Q_K<10].gain.describe()[["count","mean","min","max"]].round(2).to_dict())
print("gain high(Q_K>=10):",d[d.Q_K>=10].gain.describe()[["count","mean","min","max"]].round(2).to_dict())
sl,ic,r,p,se=stats.linregress(np.log(d.Q_K),np.log(d.Q_H)); print(f"log Q_H = {ic:.3f}+{sl:.3f} log Q_K, R2={r**2:.3f}")

print("\n=== Exceedance of drinking water limits (BiH 40/10) ===")
print("SO4>250:", (df.SO4>250).sum(), "of 36; TC>0:", (df.TC>0).sum(), "E.coli>0:", (df.EC_coli>0).sum(), "FS>0:", (df.FS>0).sum(), "HPC37>20:",(df.HPC37>20).sum(),"HPC22>100:",(df.HPC22>100).sum(), "Turb>1 (EU):",(df.Turb>1).sum())

print("\n=== Mann-Kendall (seasonal-free) on monthly series ===")
import itertools
def mk(x):
    x=np.asarray(x); n=len(x); s=sum(np.sign(x[j]-x[i]) for i,j in itertools.combinations(range(n),2))
    var=n*(n-1)*(2*n+5)/18; z=(s-np.sign(s))/np.sqrt(var); return z,2*(1-stats.norm.cdf(abs(z)))
for v in ["EC","SO4","TH","NO3","Cl","KMnO4","Q_K","TC","FS","T"]:
    z,p=mk(df.sort_values(["year","month"])[v].ffill().values)
    print(f"{v:8s} Z={z:6.2f} p={p:.3f}")

print("\n=== PCA (physchem) ===")
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
pc=["T","EC","pH","KMnO4","NO3","Cl","CaH","MgH","SO4","DO","Turb","Q_K"]
X=StandardScaler().fit_transform(df[pc].fillna(df[pc].median()))
p=PCA().fit(X); print("explained:",np.round(p.explained_variance_ratio_[:4],3))
load=pd.DataFrame(p.components_[:3].T,index=pc,columns=["PC1","PC2","PC3"]).round(2); print(load)
