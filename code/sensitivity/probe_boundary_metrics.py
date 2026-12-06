import numpy as np, pandas as pd, json
from scipy import stats
SRC=r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\probe_boundary.csv"
d=pd.read_csv(SRC).rename(columns={"accessibility_pct":"pct"})
res={}
for probe,g_p in d.groupby("probe"):
    ch=(g_p.groupby(["structure_pdb","chain"]).agg(mean=("pct","mean")).reset_index())
    ch=ch.sort_values(["structure_pdb","mean"])
    out=[]
    for s,g in ch.groupby("structure_pdb"):
        v=np.sort(g["mean"].to_numpy()); gaps=np.diff(v)
        k=int(np.argmax(gaps)); thr=0.5*(v[k]+v[k+1])
        out.append(g.assign(end=g["mean"]>thr, threshold=thr, gap=float(gaps[k])))
    ch=pd.concat(out).reset_index(drop=True)
    wide=(g_p.merge(ch[["structure_pdb","chain","end"]],on=["structure_pdb","chain"])
            .groupby(["structure_pdb","sequence_position","end"])["pct"].mean().unstack("end")).dropna()
    wide["delta"]=wide[True]-wide[False]
    w=stats.wilcoxon(wide[True],wide[False])
    rng=np.random.default_rng(7)
    bs=rng.choice(wide["delta"].values,(20000,len(wide)),replace=True)
    med=np.median(bs,axis=1)
    per={}
    for s,g in ch.groupby("structure_pdb"):
        sub=g_p[g_p.structure_pdb==s].merge(g[["chain","end"]],on="chain")
        per[s]=dict(interior=round(float(sub[~sub.end]["pct"].mean()),2),
                    end=round(float(sub[sub.end]["pct"].mean()),2),
                    n_end=int(g.end.sum()), n=int(len(g)),
                    gap=round(float(g.gap.iloc[0]),2))
    res[probe]=dict(n_pairs=int(len(wide)),median=round(float(wide["delta"].median()),2),
                    mean=round(float(wide["delta"].mean()),2),
                    ci=(round(float(np.percentile(med,2.5)),2),round(float(np.percentile(med,97.5)),2)),
                    frac_gt20=round(float((wide["delta"]>20).mean()*100),1),
                    ratio=round(float((wide[True]/wide[False]).median()),2),
                    p=float(w.pvalue), per=per)
    print(probe,json.dumps({k:v for k,v in res[probe].items() if k!="per"},indent=1))
    print(pd.DataFrame(per).T.to_string())
json.dump({str(k):v for k,v in res.items()},open(r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\probe_summary.json","w"),indent=1)

# class stability vs 1.4
def cls(probe):
    g=d[d.probe==probe]
    ch=(g.groupby(["structure_pdb","chain"]).agg(mean=("pct","mean")).reset_index()).sort_values(["structure_pdb","mean"])
    out=[]
    for s,gg in ch.groupby("structure_pdb"):
        v=np.sort(gg["mean"].to_numpy()); gaps=np.diff(v); k=int(np.argmax(gaps)); thr=0.5*(v[k]+v[k+1])
        out.append(gg.assign(end=gg["mean"]>thr))
    c=pd.concat(out); return c.set_index(["structure_pdb","chain"])["end"]
base=cls(1.4)
for p in (1.2,1.6):
    c=cls(p); print("class agreement",p,":",int((c==base.reindex(c.index)).sum()),"/",len(base))
