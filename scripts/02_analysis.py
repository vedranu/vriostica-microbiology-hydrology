"""
02_analysis.py — all statistics, tables and figures for:
Hydrological drivers of faecal indicator bacteria and heterotrophic plate counts at a karst drinking-water source: three years of monthly monitoring at the Vrioštica spring (Bosnia and Herzegovina)
Reads data/processed/vriostica_tidy.csv, writes everything to outputs/. Run after 01_prepare_data.py.
"""
import pandas as pd, numpy as np, warnings, json, os
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm, statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.preprocessing import StandardScaler
from scipy.cluster.hierarchy import linkage, fcluster
import matplotlib; matplotlib.use("Agg"); import matplotlib.ticker
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent          # repository root
S = str(ROOT / "data" / "processed") + "/"             # tidy data
OUT = str(ROOT / "outputs") + "/"; os.makedirs(OUT, exist_ok=True)   # tables, figures, results.json
C1,C2,C3,C4="#2a78d6","#eb6834","#1baf7a","#eda100"
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.grid":True,"grid.color":"#e6e6e6","grid.linewidth":0.6})
df=pd.read_csv(S+"vriostica_tidy.csv").sort_values(["year","month"]).reset_index(drop=True)
df["date"]=pd.to_datetime(dict(year=df.year,month=df.month,day=15)); df["lQ"]=np.log10(df.Q_K); df["lTurb"]=np.log10(df.Turb.clip(lower=0.01))
df["Q_lag1"]=df.Q_K.shift(1); df["dQ"]=df.Q_K-df.Q_lag1; df["rising"]=(df.dQ>0).astype(float); df.loc[df.dQ.isna(),"rising"]=np.nan   # first month has no previous month (n = 35)
# hydrological clusters as in paper 1
pcv=["T","EC","pH","DO","Turb","KMnO4","NO3","Cl","CaH","MgH","SO4","Q_K"]
X=StandardScaler().fit_transform(df[pcv]); df["cluster"]=fcluster(linkage(X,"ward"),3,"maxclust")
cmap={1:"low-flow",2:"high-flow",3:"intermediate"}; df["regime"]=df.cluster.map(cmap)
mic=["TC","EC_coli","FS","HPC37","HPC22"]
mnames={"TC":"Total coliforms (CFU/100 mL)","EC_coli":"E. coli (CFU/100 mL)","FS":"Intestinal enterococci (CFU/100 mL)","HPC37":"HPC 37 °C (CFU/mL)","HPC22":"HPC 22 °C (CFU/mL)"}
limits={"TC":0,"EC_coli":0,"FS":0,"HPC37":20,"HPC22":100}
res={}
# ---- Table 1: descriptives, detection, exceedance
rows=[]
for v in mic:
    x=df[v]; gm=np.exp(np.log(x+1).mean())-1
    rows.append(dict(Parameter=mnames[v],Median=x.median(),IQR=f"{x.quantile(.25):.4g}–{x.quantile(.75):.4g}",GeoMean=gm,Min=x.min(),Max=x.max(),Detected=int((x>0).sum()),Exceed=int((x>limits[v]).sum()),Exceed_pct=100*(x>limits[v]).mean(),
        med2017=df[df.year==2017][v].median(),med2018=df[df.year==2018][v].median(),med2019=df[df.year==2019][v].median(),KW_p=stats.kruskal(*[df[df.year==y][v] for y in (2017,2018,2019)]).pvalue,
        med_wet=df[df.season=="wet"][v].median(),med_dry=df[df.season=="dry"][v].median(),MW_p=stats.mannwhitneyu(df[df.season=="wet"][v],df[df.season=="dry"][v]).pvalue))
t1=pd.DataFrame(rows); t1["MW_p_BH"]=multipletests(t1.MW_p,method="fdr_bh")[1]; t1.round(3).to_csv(OUT+"table1_micro_desc.csv",index=False); print(t1.round(3).to_string())
res["all_three_absent"]=int(((df.TC==0)&(df.EC_coli==0)&(df.FS==0)).sum())
res["Ecoli_and_FS_absent"]=int(((df.EC_coli==0)&(df.FS==0)).sum())
res["Ecoli_gt10"]=int((df.EC_coli>10).sum()); res["TC_gt100"]=int((df.TC>100).sum())
res["CP_detected"]=int((df.CP>0).sum())
# ---- by regime
reg=df.groupby("regime")[mic+["Q_K","Turb","T"]].median().round(1); reg["n"]=df.regime.value_counts(); reg.to_csv(OUT+"table2_by_regime.csv"); print(reg)
res["KW_regime"]={v:float(stats.kruskal(*[df[df.regime==r][v] for r in df.regime.unique()]).pvalue) for v in mic}
# Nov-Dec "first flush" vs other months
df["nd"]=df.month.isin([11,12])
res["NovDec_vs_rest"]={v:dict(med_nd=float(df[df.nd][v].median()),med_rest=float(df[~df.nd][v].median()),p=float(stats.mannwhitneyu(df[df.nd][v],df[~df.nd][v]).pvalue)) for v in mic}
res["FS_present_NovDec"]=int((df[df.nd].FS>0).sum()); res["FS_present_rest"]=int((df[~df.nd].FS>0).sum())
res["fisher_FS_NovDec"]=float(stats.fisher_exact([[int((df[df.nd].FS>0).sum()),int((df[df.nd].FS==0).sum())],[int((df[~df.nd].FS>0).sum()),int((df[~df.nd].FS==0).sum())]]).pvalue)
# ---- Table 3: Spearman with environmental drivers
env=["Q_K","Turb","T","EC","KMnO4","NO3","DO","dQ"]
rows=[]; ps=[]
for v in mic:
    r={"Parameter":v}
    for e in env:
        d=df[[v,e]].dropna(); rr=stats.spearmanr(d[v],d[e]); r[e]=rr.statistic; r[e+"_p"]=rr.pvalue; ps.append(rr.pvalue)
    rows.append(r)
t3=pd.DataFrame(rows); padj=multipletests(ps,method="fdr_bh")[1]
k=0
for i in range(len(mic)):
    for e in env: t3.loc[i,e+"_pBH"]=padj[k]; k+=1
t3.round(3).to_csv(OUT+"table3_spearman_env.csv",index=False); print(t3[["Parameter"]+env].round(2).to_string())
# ---- Negative binomial GLMs
gl=[]
for v in ["TC","EC_coli","FS","HPC37","HPC22"]:
    for form in [f"{v} ~ lQ", f"{v} ~ lTurb", f"{v} ~ lQ + lTurb", f"{v} ~ lQ + lTurb + C(season)"]:
        try:
            m=smf.negativebinomial(form,df).fit(disp=0,maxiter=200)
            gl.append(dict(model=form,AIC=m.aic,params={k:round(float(x),3) for k,x in m.params.items()},p={k:round(float(x),4) for k,x in m.pvalues.items()},pseudoR2=m.prsquared))
        except Exception as ex: gl.append(dict(model=form,err=str(ex)))
json.dump(gl,open(OUT+"table4_negbin.json","w"),indent=1,default=float)
for g in gl: print(g.get("model"),round(g.get("AIC",np.nan),1),g.get("params"),g.get("p"))
# ---- Logistic regressions + ROC
bins={"FS_pos":(df.FS>0).astype(int),"Ecoli_gt10":(df.EC_coli>10).astype(int),"TC_gt100":(df.TC>100).astype(int)}
lg=[]
for name,y in bins.items():
    df[name]=y
    for pred in ["lQ","lTurb","rising"]:
        try:
            m=smf.logit(f"{name} ~ {pred}",df).fit(disp=0)
            auc=roc_auc_score(y,df[pred].fillna(0))
            lg.append(dict(outcome=name,predictor=pred,coef=float(m.params[pred]),OR=float(np.exp(m.params[pred])),p=float(m.pvalues[pred]),AUC=auc,n_pos=int(y.sum())))
        except Exception as ex: lg.append(dict(outcome=name,predictor=pred,err=str(ex)))
lgd=pd.DataFrame(lg); lgd.round(3).to_csv(OUT+"table5_logistic.csv",index=False); print(lgd.round(3))
# Youden threshold for turbidity predicting FS presence and TC>100
def youden(y,x):
    fpr,tpr,thr=roc_curve(y,x); j=tpr-fpr; i=j.argmax(); return dict(threshold=float(thr[i]),sens=float(tpr[i]),spec=float(1-fpr[i]),AUC=float(roc_auc_score(y,x)))
res["youden_turb_FS"]=youden(df.FS_pos,df.Turb); res["youden_Q_FS"]=youden(df.FS_pos,df.Q_K)
res["youden_turb_TC100"]=youden(df.TC_gt100,df.Turb); res["youden_Q_TC100"]=youden(df.TC_gt100,df.Q_K)
res["youden_turb_Ecoli10"]=youden(df.Ecoli_gt10,df.Turb)
# ---- Turbidity 1 NTU rule: microbial values when Turb>1 vs <=1
hi=df[df.Turb>1]; lo=df[df.Turb<=1]
res["turb_gt1_n"]=int(len(hi)); res["turb_gt1"]={v:dict(med_hi=float(hi[v].median()),med_lo=float(lo[v].median()),p=float(stats.mannwhitneyu(hi[v],lo[v]).pvalue)) for v in mic}
# ---- HPC vs temperature/EC (residence-time proxy)
res["HPC_vs_EC"]={v:list(map(float,stats.spearmanr(df[v],df.EC))) for v in ["HPC22","HPC37"]}
# ---- CCME WQI per year (drinking water, source): variables with limits
lim={"TC":0,"EC_coli":0,"FS":0,"HPC37":20,"HPC22":100,"Turb":1,"SO4":250,"NO3":50,"Cl":250,"EC":2500,"NH3":0.5,"KMnO4":5}
def ccme(d):
    fails=[]; tests=0; failed=0; exc=[]
    for v,l in lim.items():
        x=d[v].dropna(); tests+=len(x)
        f=x[x>l]; failed+=len(f)
        if len(f): fails.append(v)
        for val in f:
            exc.append(val/l-1 if l>0 else val)  # for zero limits use raw excursion (count based); cap
    F1=100*len(fails)/len(lim); F2=100*failed/tests
    nse=sum(min(e,100) for e in exc)/tests; F3=nse/(0.01*nse+0.01)
    return dict(F1=F1,F2=F2,F3=F3,WQI=100-np.sqrt(F1**2+F2**2+F3**2)/1.732)
res["CCME_by_year"]={int(y):ccme(df[df.year==y]) for y in (2017,2018,2019)}; res["CCME_all"]=ccme(df)
# physico-chemical only WQI
lim_pc={k:v for k,v in lim.items() if k not in mic}
def ccme_pc(d):
    fails=[];tests=0;failed=0;exc=[]
    for v,l in lim_pc.items():
        x=d[v].dropna(); tests+=len(x); f=x[x>l]; failed+=len(f)
        if len(f): fails.append(v)
        exc+= [val/l-1 for val in f]
    F1=100*len(fails)/len(lim_pc); F2=100*failed/tests; nse=sum(exc)/tests if tests else 0; F3=nse/(0.01*nse+0.01)
    return dict(F1=F1,F2=F2,F3=F3,WQI=100-np.sqrt(F1**2+F2**2+F3**2)/1.732)
res["CCME_pc_all"]=ccme_pc(df)
# ---- FIGURES
fig,ax=plt.subplots(4,1,figsize=(7.2,7.6),sharex=True)
ax[0].plot(df.date,df.Q_K,color=C1,lw=1.6,marker="o",ms=3); ax[0].set_ylabel("Q Klobuk (m³/s)")
ax[0].bar(df.date,df.Turb*10,width=12,color=C2,alpha=.6); ax[0].text(df.date.iloc[0],45,"bars: turbidity ×10 (NTU)",fontsize=7,color=C2)
ax[1].plot(df.date,df.TC+1,color=C1,lw=1.4,marker="o",ms=3,label="Total coliforms"); ax[1].plot(df.date,df.EC_coli+1,color=C2,lw=1.4,marker="s",ms=3,label="E. coli"); ax[1].plot(df.date,df.FS+1,color=C3,lw=1.4,marker="^",ms=3,label="Intestinal enterococci"); ax[1].set_yscale("log"); ax[1].set_ylabel("CFU/100 mL + 1"); ax[1].legend(frameon=False,ncol=3,fontsize=7)
ax[2].plot(df.date,df.HPC22,color=C1,lw=1.4,marker="o",ms=3,label="HPC 22 °C"); ax[2].plot(df.date,df.HPC37,color=C2,lw=1.4,marker="s",ms=3,label="HPC 37 °C"); ax[2].set_yscale("log"); ax[2].set_ylabel("CFU/mL"); ax[2].legend(frameon=False,ncol=2,fontsize=7)
ax[2].axhline(100,color=C1,ls=":",lw=.8); ax[2].axhline(20,color=C2,ls=":",lw=.8)
ax[3].plot(df.date,df["T"],color=C1,lw=1.4,marker="o",ms=3); ax[3].set_ylabel("Water temperature (°C)")
for a in ax:
    for y in (2017,2018,2019): a.axvspan(pd.Timestamp(y,5,1),pd.Timestamp(y,10,31),color="#f4e9d6",alpha=.5,lw=0)
ax[3].set_xlabel("Sampling month (2017–2019); shaded = dry season (May–Oct)")
plt.tight_layout(); plt.savefig(OUT+"fig1_micro_timeseries.png",dpi=600); plt.close()

fig,axs=plt.subplots(1,5,figsize=(7.4,2.7))
order=["high-flow","intermediate","low-flow"]
for a,v in zip(axs,mic):
    bp=a.boxplot([df[df.regime==r][v]+1 for r in order],tick_labels=["high","interm.","low"],widths=.6,patch_artist=True,medianprops=dict(color="#222"))
    for patch,c in zip(bp["boxes"],(C1,C3,C2)): patch.set_facecolor(c); patch.set_alpha(.75)
    a.set_yscale("log"); a.set_title(mnames[v].split(" (")[0],fontsize=8); a.tick_params(axis="x",labelsize=7)
    a.text(.5,.97,f"KW p = {res['KW_regime'][v]:.3f}",transform=a.transAxes,ha="center",va="top",fontsize=7)
axs[0].set_ylabel("count + 1 (log)"); fig.text(.5,.01,"Hydrological regime (Ward clusters of physico-chemical + discharge data)",ha="center",fontsize=8)
plt.tight_layout(rect=(0,.04,1,1)); plt.savefig(OUT+"fig2_regime_box.png",dpi=600); plt.close()

fig,axs=plt.subplots(2,3,figsize=(7.2,5.0))
letters=iter("abcdef")
for j,(x,xl) in enumerate([("Q_K","Q Klobuk (m³/s)"),("Turb","Turbidity (NTU)")]):
    for a,v in zip(axs[j],["TC","FS","HPC22"]):
        # semi-transparent markers with dark edges so that coinciding samples remain visible
        a.scatter(df[x].clip(lower=0.01),df[v]+1,s=20,color=[C1 if s=="wet" else C2 for s in df.season],alpha=.7,edgecolor="#333",lw=.4,zorder=3,clip_on=False)
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(xl)
        # explicit, plain-number ticks so that axis labels cannot overlap
        xt=[3,10,30,60] if x=="Q_K" else [0.01,0.1,1,10]
        a.set_xticks(xt); a.set_xticklabels([f"{t:g}" for t in xt]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        if x=="Q_K": a.set_xlim(2.3,90)
        else: a.set_xlim(0.007,13)
        lo,hi=(df[v]+1).min(),(df[v]+1).max(); a.set_ylim(lo/1.6,hi*1.8)
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        rr=stats.spearmanr(df[x],df[v]); ptxt="p < 0.001" if rr.pvalue<0.001 else f"p = {rr.pvalue:.3f}"
        a.set_title(f"({next(letters)}) "+mnames[v].split(" (")[0]+"\n"+f"ρ = {rr.statistic:.2f}, {ptxt}".replace("-","−"),fontsize=8,linespacing=1.4)
        a.set_ylabel("count + 1 (CFU/mL)" if v=="HPC22" else "count + 1 (CFU/100 mL)",fontsize=7.5)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([],[],marker="o",ls="",mfc=C1,mec="#333",mew=.4,alpha=.8,label="wet season (Nov-Apr)"),Line2D([],[],marker="o",ls="",mfc=C2,mec="#333",mew=.4,alpha=.8,label="dry season (May-Oct)")],loc="lower center",ncol=2,frameon=False,fontsize=8)
plt.tight_layout(rect=(0,.05,1,1),w_pad=1.2,h_pad=1.4); plt.savefig(OUT+"fig3_scatter.png",dpi=600); plt.close()

fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
for a,(name,lab) in zip(ax,[("FS_pos","Intestinal enterococci detected"),("TC_gt100","Total coliforms > 100 CFU/100 mL")]):
    for pred,c,l in [("Turb",C2,"Turbidity"),("Q_K",C1,"Discharge")]:
        fpr,tpr,_=roc_curve(df[name],df[pred]); a.plot(fpr,tpr,color=c,lw=1.6,label=f"{l} (AUC = {roc_auc_score(df[name],df[pred]):.2f})")
    a.plot([0,1],[0,1],color="#999",ls="--",lw=.8); a.set_xlabel("1 − specificity"); a.set_ylabel("Sensitivity"); a.set_title(lab,fontsize=9); a.legend(frameon=False,fontsize=7,loc="lower right")
plt.tight_layout(); plt.savefig(OUT+"fig4_roc.png",dpi=600); plt.close()

# heatmap month x year exceedance score
fig,axs=plt.subplots(1,3,figsize=(7.2,2.6))
for a,v,vmax in zip(axs,["EC_coli","FS","TC"],[50,50,500]):
    M=df.pivot(index="year",columns="month",values=v).values
    im=a.imshow(np.log10(M+1),cmap="Blues",aspect="auto",vmin=0,vmax=np.log10(vmax+1))
    a.set_xticks(range(12)); a.set_xticklabels(["J","F","M","A","M","J","J","A","S","O","N","D"],fontsize=7); a.set_yticks(range(3)); a.set_yticklabels([2017,2018,2019],fontsize=7); a.set_title(mnames[v].split(" (")[0],fontsize=8.5); a.grid(False)
    for i in range(3):
        for j in range(12): a.text(j,i,int(M[i,j]),ha="center",va="center",fontsize=5.5,color="white" if M[i,j]>vmax/4 else "#222")
plt.tight_layout(); plt.savefig(OUT+"fig5_heatmap.png",dpi=600); plt.close()
df.to_csv(OUT+"data_with_regime.csv",index=False)
json.dump(res,open(OUT+"results.json","w"),indent=1,default=float); print(json.dumps(res,indent=1,default=float))
