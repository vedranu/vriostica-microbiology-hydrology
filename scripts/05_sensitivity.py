"""
05_sensitivity.py - robustness and sensitivity analyses.
Reads outputs/data_with_regime.csv (written by 02_analysis.py), writes outputs/sensitivity.json,
outputs/table6_irr_full_models.csv and outputs/fig6_influence.png.
"""
import json, warnings, numpy as np, pandas as pd, scipy.stats as st
import statsmodels.api as sm, statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif
from statsmodels.stats.proportion import proportion_confint
from sklearn.metrics import roc_auc_score
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
warnings.filterwarnings("ignore")
ROOT=Path(__file__).resolve().parent.parent; OUT=str(ROOT/"outputs")+"/"
d=pd.read_csv(OUT+"data_with_regime.csv"); RNG=np.random.default_rng(20261118)
mic=["TC","EC_coli","FS","HPC37","HPC22"]; R={}
d["wet"]=(d.season=="wet").astype(int); nd=d.month.isin([11,12]); nov17=(d.year==2017)&(d.month==11)
LOQ=0.01; R["turb_censored_n"]=int((d.Turb<LOQ).sum()); R["turb_censored_years"]=sorted(d[d.Turb<LOQ].year.unique().tolist())
R["turb_summary"]=dict(median=float(d.Turb.median()),q1=float(d.Turb.quantile(.25)),q3=float(d.Turb.quantile(.75)),max=float(d.Turb.max()))
R["T_range"]=[float(d["T"].min()),float(d["T"].max())]

# 1. Nov-Dec contrast with and without the November 2017 sample; rank-biserial effect size
def rb(a,b):
    u=st.mannwhitneyu(a,b,alternative="two-sided"); return dict(p=float(u.pvalue),rank_biserial=float(2*u.statistic/(len(a)*len(b))-1),med_a=float(np.median(a)),med_b=float(np.median(b)),n_a=len(a),n_b=len(b))
R["novdec"]={v:dict(all=rb(d[nd][v],d[~nd][v]),without_nov2017=rb(d[nd&~nov17][v],d[~nd][v])) for v in mic}
R["novdec_samples"]=d[nd][["sampling_date","year","month","Q_K","Turb","TC","EC_coli","FS"]].to_dict("records")

# 2. Negative-binomial full models: IRR with 95 % CI, with and without November 2017, leave-one-out
def nbfit(x,v,form="lQ + lTurb + C(season)"):
    m=smf.negativebinomial(f"{v} ~ {form}",x).fit(disp=0,maxiter=500); ci=m.conf_int()
    return {k:dict(coef=float(m.params[k]),irr=float(np.exp(m.params[k])),lo=float(np.exp(ci.loc[k,0])),hi=float(np.exp(ci.loc[k,1])),p=float(m.pvalues[k])) for k in m.params.index if k not in("Intercept","alpha")} | dict(alpha=float(m.params["alpha"]),aic=float(m.aic),n=int(m.nobs))
R["nb_full"]={v:nbfit(d,v) for v in mic}
R["nb_full_without_nov2017"]={v:nbfit(d[~nov17],v) for v in mic}
loo=[]
for i in d.index:
    f=nbfit(d.drop(i),"TC"); loo.append(dict(year=int(d.year[i]),month=int(d.month[i]),lQ=f["lQ"]["coef"],lTurb=f["lTurb"]["coef"],season=f["C(season)[T.wet]"]["coef"]))
loo=pd.DataFrame(loo); R["nb_TC_leave_one_out"]={k:dict(min=float(loo[k].min()),max=float(loo[k].max()),full=R["nb_full"]["TC"][{"lQ":"lQ","lTurb":"lTurb","season":"C(season)[T.wet]"}[k]]["coef"]) for k in("lQ","lTurb","season")}
oth=loo[~((loo.year==2017)&(loo.month==11))]
for k in ("lQ","lTurb","season"): R["nb_TC_leave_one_out"][k].update(others_min=float(oth[k].min()),others_max=float(oth[k].max()),without_nov2017=float(loo[(loo.year==2017)&(loo.month==11)][k].iloc[0]))
rows=[]
for lab,res in (("all samples",R["nb_full"]),("without November 2017",R["nb_full_without_nov2017"])):
    for v in mic:
        for k,kn in (("lQ","log10 Q"),("lTurb","log10 turbidity"),("C(season)[T.wet]","wet season")):
            e=res[v][k]; rows.append(dict(dataset=lab,response=v,term=kn,IRR=e["irr"],CI_low=e["lo"],CI_high=e["hi"],p=e["p"]))
pd.DataFrame(rows).to_csv(OUT+"table6_irr_full_models.csv",index=False)
fig,ax=plt.subplots(1,3,figsize=(7.2,2.5))
for a,(k,t) in zip(ax,(("lQ","log$_{10}$Q"),("lTurb","log$_{10}$ turbidity"),("season","wet season"))):
    a.bar(range(36),loo[k],color=["#eb6834" if (y==2017 and m==11) else "#2a78d6" for y,m in zip(loo.year,loo.month)]); a.axhline(R["nb_TC_leave_one_out"][k]["full"],color="#222",lw=.8,ls="--"); a.axhline(0,color="#888",lw=.6)
    a.set_title(t,fontsize=9); a.set_xlabel("omitted sample (month index)",fontsize=8); a.tick_params(labelsize=7)
ax[0].set_ylabel("coefficient",fontsize=8); plt.tight_layout(); plt.savefig(OUT+"fig6_influence.png",dpi=600); plt.close()

# 3. Censored turbidity: sensitivity of the TC model to the substitution rule
R["turb_substitution"]={}
for lab,val in (("LOQ",0.01),("LOQ/2",0.005),("LOQ/sqrt2",0.01/np.sqrt(2))):
    x=d.copy(); x["lTurb"]=np.log10(np.where(x.Turb<LOQ,val,x.Turb)); R["turb_substitution"][lab]=nbfit(x,"TC")["lTurb"]
R["turb_substitution"]["censored_dropped"]=nbfit(d[d.Turb>=LOQ],"TC")["lTurb"]
R["spearman_FS_turb_uncensored"]=[float(z) for z in st.spearmanr(d[d.Turb>=LOQ].FS,d[d.Turb>=LOQ].Turb)]

# 4. Detection of enterococci: 2 x 2 table, risk ratio, odds ratio with CI, Fisher exact test
x=d.dropna(subset=["rising"]); tab=pd.crosstab(x.rising,x.FS_pos); a,b,c_,e=tab.loc[1,1],tab.loc[1,0],tab.loc[0,1],tab.loc[0,0]
m=smf.logit("FS_pos ~ rising",x).fit(disp=0); ci=np.exp(m.conf_int().loc["rising"])
R["FS_rising"]=dict(n=int(len(x)),pos_rising=int(a),n_rising=int(a+b),pos_not=int(c_),n_not=int(c_+e),prop_rising=float(a/(a+b)),prop_not=float(c_/(c_+e)),risk_ratio=float((a/(a+b))/(c_/(c_+e))),OR=float(np.exp(m.params["rising"])),OR_lo=float(ci[0]),OR_hi=float(ci[1]),p_wald=float(m.pvalues["rising"]),p_fisher=float(st.fisher_exact([[a,b],[c_,e]])[1]))
m=smf.logit("FS_pos ~ lTurb",d).fit(disp=0); ci=np.exp(m.conf_int().loc["lTurb"]); R["FS_lTurb"]=dict(OR=float(np.exp(m.params["lTurb"])),OR_lo=float(ci[0]),OR_hi=float(ci[1]),p=float(m.pvalues["lTurb"]))
x2=d.dropna(subset=["rising"]); m=smf.logit("TC_gt100 ~ rising",x2).fit(disp=0); ci=np.exp(m.conf_int().loc["rising"]); R["TC100_rising"]=dict(OR=float(np.exp(m.params["rising"])),OR_lo=float(ci[0]),OR_hi=float(ci[1]),p=float(m.pvalues["rising"]))

# 5. Turbidity as a surrogate: bootstrap CI of AUC, exact CI of sensitivity/specificity, leave-one-out threshold
y=d.FS_pos.values; s=d.Turb.values; auc=roc_auc_score(y,s); bs=[]
for _ in range(5000):
    i=RNG.integers(0,len(y),len(y))
    if 0<y[i].sum()<len(y): bs.append(roc_auc_score(y[i],s[i]))
def youden(yy,ss):
    best=(-1,None)
    for t in np.unique(ss):
        se=((ss>=t)&(yy==1)).sum()/(yy==1).sum(); sp=((ss<t)&(yy==0)).sum()/(yy==0).sum()
        if se+sp-1>best[0]: best=(se+sp-1,t)
    return best[1]
thr=youden(y,s); tp=int(((s>=thr)&(y==1)).sum()); tn=int(((s<thr)&(y==0)).sum()); P_=int(y.sum()); N_=int((1-y).sum())
pred=[]
for i in range(len(y)):
    k=np.arange(len(y))!=i; pred.append(int(s[i]>=youden(y[k],s[k])))
pred=np.array(pred)
R["turb_surrogate"]=dict(auc=float(auc),auc_lo=float(np.percentile(bs,2.5)),auc_hi=float(np.percentile(bs,97.5)),threshold=float(thr),sens=tp/P_,sens_ci=[float(z) for z in proportion_confint(tp,P_,method="beta")],spec=tn/N_,spec_ci=[float(z) for z in proportion_confint(tn,N_,method="beta")],
    loo_sens=float(((pred==1)&(y==1)).sum()/P_),loo_spec=float(((pred==0)&(y==0)).sum()/N_),n_above_threshold=int((s>=thr).sum()))

# 6. Serial dependence and collinearity
R["lag1"]={v:[float(z) for z in st.spearmanr(np.log10(d[v]+1)[:-1],np.log10(d[v]+1)[1:])] for v in mic+["Q_K","Turb"]}
X=sm.add_constant(d[["lQ","lTurb","wet"]]); R["vif"]={c:float(vif(X.values,i)) for i,c in enumerate(X.columns) if c!="const"}
R["spearman_predictors"]=d[["lQ","lTurb","wet"]].corr(method="spearman").round(3).to_dict()

# 7. Regime-independent grouping: discharge terciles
d["Qterc"]=pd.qcut(d.Q_K,3,labels=["low","mid","high"])
R["Q_terciles"]={v:dict(medians={k:float(g[v].median()) for k,g in d.groupby("Qterc",observed=True)},kw_p=float(st.kruskal(*[g[v] for _,g in d.groupby("Qterc",observed=True)]).pvalue)) for v in mic}

names={"TC":"Total coliforms","EC_coli":"E. coli","FS":"Intestinal enterococci","HPC37":"HPC 37 °C","HPC22":"HPC 22 °C"}
fig,ax=plt.subplots(1,5,figsize=(7.4,2.7))
for a_,v in zip(ax,mic):
    bp=a_.boxplot([d[d.Qterc==k][v]+1 for k in ("low","mid","high")],tick_labels=["low","mid","high"],widths=.6,patch_artist=True,medianprops=dict(color="#222"))
    for patch,c in zip(bp["boxes"],("#eb6834","#1baf7a","#2a78d6")): patch.set_facecolor(c); patch.set_alpha(.75)
    a_.set_yscale("log"); a_.set_title(names[v],fontsize=8); a_.tick_params(labelsize=7); a_.text(.5,.94,f"KW p = {R['Q_terciles'][v]['kw_p']:.3f}",transform=a_.transAxes,ha="center",fontsize=6.5)
ax[0].set_ylabel("count + 1 (log)",fontsize=8); fig.text(.5,.01,"Tercile of mean monthly discharge at Klobuk",ha="center",fontsize=8)
plt.tight_layout(rect=(0,.04,1,1)); plt.savefig(OUT+"fig7_terciles_box.png",dpi=600); plt.close()
R["Q_tercile_bounds"]=[float(z) for z in d.Q_K.quantile([0,1/3,2/3,1])]; R["Q_tercile_n"]={k:int(n) for k,n in d.Qterc.value_counts().items()}
R["Q_tercile_medQ"]={k:float(g.Q_K.median()) for k,g in d.groupby("Qterc",observed=True)}; R["Q_tercile_medTurb"]={k:float(g.Turb.median()) for k,g in d.groupby("Qterc",observed=True)}
# 8. E. coli: the four highest counts and their context; HPC extremes
R["Ecoli_top4"]=d.sort_values("EC_coli",ascending=False).head(4)[["year","month","Q_K","Turb","EC_coli","FS","TC"]].to_dict("records")
R["HPC22_top4"]=d.sort_values("HPC22",ascending=False).head(4)[["year","month","Q_K","T","HPC22","HPC37"]].to_dict("records")
R["spearman_Ecoli_FS"]=[float(z) for z in st.spearmanr(d.EC_coli,d.FS)]
R["spearman_Ecoli_TC"]=[float(z) for z in st.spearmanr(d.EC_coli,d.TC)]
R["spearman_HPC22_month_dry"]=rb(d[d.season=="dry"].HPC22,d[d.season=="wet"].HPC22)
# 9. Second sample of November 2018 (28 Nov, not in the master table): values transcribed from
#    data/raw/Obrada_Izvor Vrioštice_2018_s grafom_Doktorski-Lana.xlsx, column "28.11.2018."
extra=dict(year=2018,month=11,Q_K=76.8,Turb=4.9,T=11.0,EC=408,TC=2400,EC_coli=59,FS=75,HPC37=160,HPC22=140,season="wet")
R["extra_28Nov2018"]=extra
e=d[["year","month","Q_K","Turb","TC","EC_coli","FS","HPC37","HPC22","season"]].copy(); e=pd.concat([e,pd.DataFrame([{k:extra[k] for k in e.columns}])],ignore_index=True)
e["lQ"]=np.log10(e.Q_K); e["lTurb"]=np.log10(e.Turb.clip(lower=0.01)); e["FS_pos"]=(e.FS>0).astype(int)
R["n37"]=dict(nb_TC=nbfit(e,"TC"),nb_TC_without_nov2017=nbfit(e[~((e.year==2017)&(e.month==11))],"TC"),nb_FS_turb=nbfit(e,"FS","lTurb"),nb_Ecoli=nbfit(e,"EC_coli"),
    spearman_TC_turb=[float(z) for z in st.spearmanr(e.TC,e.Turb)],spearman_FS_turb=[float(z) for z in st.spearmanr(e.FS,e.Turb)],spearman_Ecoli_turb=[float(z) for z in st.spearmanr(e.EC_coli,e.Turb)],
    spearman_TC_Q=[float(z) for z in st.spearmanr(e.TC,e.Q_K)],spearman_FS_Q=[float(z) for z in st.spearmanr(e.FS,e.Q_K)],auc_turb_FS=float(roc_auc_score(e.FS_pos,e.Turb)),
    turb_gt1_n=int((e.Turb>1).sum()),turb_gt1_FSpos=int(((e.Turb>1)&(e.FS>0)).sum()))
R["n36"]=dict(spearman_TC_turb=[float(z) for z in st.spearmanr(d.TC,d.Turb)],spearman_Ecoli_turb=[float(z) for z in st.spearmanr(d.EC_coli,d.Turb)],nb_FS_turb=nbfit(d,"FS","lTurb"),nb_FS_turb_without_nov2017=nbfit(d[~nov17],"FS","lTurb"))
json.dump(R,open(OUT+"sensitivity.json","w"),indent=1,default=lambda o:o.item() if hasattr(o,"item") else str(o))
print(json.dumps(R,indent=1,default=lambda o:o.item() if hasattr(o,"item") else str(o)))
