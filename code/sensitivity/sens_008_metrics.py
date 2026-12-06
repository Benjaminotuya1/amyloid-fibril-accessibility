import pandas as pd, numpy as np, json
from scipy import stats
p=r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\008_VascularSparing_Abeta_PeptideDesign\003_md_epitope_analysis\sasa_out\sensitivity_long.csv"
df=pd.read_csv(p)
plaque=["7Q4B","7Q4M","8EZD","8EZE"]; vessel=["8QN6","9WTW","8FF2","8FF3","8BG0"]
out=[]
for name,g in df.groupby("setting"):
    piv=g.pivot_table(index="resid",columns="pdb",values="sasa_rel")
    pm=piv[[c for c in plaque if c in piv]].mean(axis=1,skipna=True)
    vm=piv[[c for c in vessel if c in piv]].mean(axis=1,skipna=True)
    n_pl=piv[[c for c in plaque if c in piv]].notna().sum(axis=1)
    n_ve=piv[[c for c in vessel if c in piv]].notna().sum(axis=1)
    ok=(n_pl>0)&(n_ve>0)
    d=(vm-pm)[ok]
    rng=np.random.default_rng(7); bs=rng.choice(d.values,(20000,len(d)),replace=True).mean(axis=1); lo_,hi_=np.percentile(bs,[2.5,97.5]); ci=type("C",(),{"low":lo_,"high":hi_})
    t=stats.ttest_rel(vm[ok],pm[ok]); wl=stats.wilcoxon(vm[ok],pm[ok])
    win=((pm.index>=9)&(pm.index<=13)&ok)
    m35=ok&(pm.index==35)
    # 8QN7 added
    v2=vessel+["8QN7"]
    vm2=piv[[c for c in v2 if c in piv]].mean(axis=1,skipna=True)
    n2=piv[[c for c in v2 if c in piv]].notna().sum(axis=1)
    ok2=(n_pl>0)&(n2>0)
    d2=(vm2-pm)[ok2]
    win2=((pm.index>=9)&(pm.index<=13)&ok2)
    out.append(dict(setting=name,n_pairs=int(ok.sum()),
        mean_delta=round(float(d.mean()),4),median_delta=round(float(d.median()),4),
        ci_lo=round(float(ci.low),4),ci_hi=round(float(ci.high),4),
        p_t=round(float(t.pvalue),4),p_w=round(float(wl.pvalue),4),
        win_9_13=round(float(d[win].mean()),4),
        M35=round(float(d[m35].iloc[0]),4) if m35.any() else None,
        mean_delta_8QN7=round(float(d2.mean()),4),
        win_9_13_8QN7=round(float(d2[win2].mean()),4),
        M35_8QN7=round(float(d2[ok2&(pm.index==35)].iloc[0]),4) if (ok2&(pm.index==35)).any() else None))
res=pd.DataFrame(out)
print(res.to_string(index=False))
res.to_csv(r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\sens_008_summary.csv",index=False)
