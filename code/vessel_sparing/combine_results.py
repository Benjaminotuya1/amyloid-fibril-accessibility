"""Combine exposure (SASA) and flexibility (GNM) into a candidate epitope ranking.

Composite epitope score per residue:
    score = Δexposure + 0.20 × Δflexibility
where Δ = plaque minus vessel, and flexibility is the mean normalised MSF.
The 0.20 weight is deliberately small: exposure carries the argument, flexibility
only breaks ties. Nothing here is fitted to any outcome.

Outputs: results_slab/candidate_epitopes.csv, results_slab/final_summary.txt,
         results_slab/fig5_composite.png
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results_slab")
SASA = os.path.join(HERE, "sasa_out", "per_residue_sasa_slab.csv")
GNM = os.path.join(HERE, "sasa_out", "gnm_flexibility.csv")

PLAQUE = ["7Q4B", "7Q4M", "8EZD", "8EZE"]
VESSEL = ["8QN6", "9WTW", "8FF2", "8FF3", "8BG0"]
seq = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"

sasa, msf = {}, {}
for r in csv.DictReader(open(SASA, encoding="utf-8")):
    sasa.setdefault(r["pdb"], {})[int(r["resid"])] = float(r["sasa_rel"])
for r in csv.DictReader(open(GNM, encoding="utf-8")):
    msf.setdefault(r["pdb"], {})[int(r["resid"])] = float(r["msf_norm"])

def agg(d, ids, p):
    v = [d[i][p] for i in ids if p in d.get(i, {})]
    return (float(np.mean(v)), len(v)) if v else (np.nan, 0)

rows = []
for p in range(1, 43):
    sp, n_p = agg(sasa, PLAQUE, p); sv, n_v = agg(sasa, VESSEL, p)
    fp, _ = agg(msf, PLAQUE, p); fv, _ = agg(msf, VESSEL, p)
    if np.isnan(sp) or np.isnan(sv):
        continue
    d = sp - sv
    df = (fp - fv) if not (np.isnan(fp) or np.isnan(fv)) else 0.0
    rows.append({"pos": p, "res": seq[p-1], "exposure_plaque": round(sp, 3),
                 "exposure_vessel": round(sv, 3), "n_plaque": n_p, "n_vessel": n_v,
                 "delta_exposure": round(d, 3),
                 "flex_plaque": "" if np.isnan(fp) else round(fp, 3),
                 "flex_vessel": "" if np.isnan(fv) else round(fv, 3),
                 "delta_flex": round(df, 3),
                 "composite_score": round(d + 0.20*df, 3),
                 "reliable": "yes" if (n_p >= 2 and n_v >= 2) else "single-structure"})

rows.sort(key=lambda r: r["composite_score"], reverse=True)
with open(os.path.join(OUT, "candidate_epitopes.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

top = [r for r in rows if r["reliable"] == "yes" and r["composite_score"] >= 0.10]
ps = sorted(r["pos"] for r in top)
segs, cur = [], []
for p in ps:
    if cur and p != cur[-1]+1: segs.append((cur[0], cur[-1])); cur = []
    cur.append(p)
if cur: segs.append((cur[0], cur[-1]))

L = []
L.append("FINAL CANDIDATE EPITOPE RANKING")
L.append("="*60)
L.append("score = Δexposure(plaque−vessel) + 0.20 × Δflexibility")
L.append("reliable = position covered by >=2 structures in both groups")
L.append("")
L.append(f"residues with score >= 0.10 and reliable coverage: {len(top)}")
L.append(f"contiguous candidate segments: {segs}")
L.append("")
L.append("Top 12 residues:")
for r in rows[:12]:
    L.append(f"  {r['res']}{r['pos']:<3} score={r['composite_score']:+.2f}  "
             f"exp {r['exposure_plaque']:.2f}/{r['exposure_vessel']:.2f}  "
             f"flex {r['flex_plaque']}/{r['flex_vessel']}  [{r['reliable']}]")
L.append("")
L.append("Residues where the vessel side is more exposed (must be avoided in any binder):")
for r in [x for x in rows if x["delta_exposure"] <= -0.10]:
    L.append(f"  {r['res']}{r['pos']:<3} exp {r['exposure_plaque']:.2f}/{r['exposure_vessel']:.2f}  "
             f"Δ={r['delta_exposure']:+.2f}")
txt = "\n".join(L)
open(os.path.join(OUT, "final_summary.txt"), "w", encoding="utf-8").write(txt+"\n")
print(txt)

# figure
xs = [r["pos"] for r in sorted(rows, key=lambda x: x["pos"])]
comp = [r["composite_score"] for r in sorted(rows, key=lambda x: x["pos"])]
fig, axes = plt.subplots(2, 1, figsize=(13, 7), sharex=True)
ax = axes[0]
ax.axhline(0, color="k", lw=0.8); ax.axhline(0.10, color="#c62828", ls="--", lw=0.8)
ax.bar(xs, comp, color=["#c62828" if c >= 0.10 else ("#1565c0" if c <= -0.05 else "#9e9e9e") for c in comp])
ax.set_ylabel("composite epitope score")
ax.set_title("Composite plaque-selectivity score: exposure plus flexibility", fontsize=10)
ax.grid(alpha=0.25, axis="y")

ax = axes[1]
fp = [r["flex_plaque"] for r in sorted(rows, key=lambda x: x["pos"])]
fv = [r["flex_vessel"] for r in sorted(rows, key=lambda x: x["pos"])]
ax.plot(xs, [float(v) if v != "" else np.nan for v in fp], "-o", ms=3, color="#c62828", label="plaque")
ax.plot(xs, [float(v) if v != "" else np.nan for v in fv], "-s", ms=3, color="#1565c0", label="vessel")
ax.set_xlabel("Aβ residue number"); ax.set_ylabel("relative flexibility (GNM MSF)")
ax.set_xticks(range(2, 42, 2)); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig5_composite.png"), dpi=220); plt.close()
print("\nwrote fig5_composite.png")