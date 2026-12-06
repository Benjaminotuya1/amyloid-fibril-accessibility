"""Comparative analysis on uniform slabs: plaque Ab42 vs vessel Ab40.

Groups
  plaque     7Q4B (type I), 7Q4M (type II), 8EZD (type A), 8EZE (type B)
  vessel     8QN6 (type 2 CAA), 9WTW (Flemish A21G, familial CAA)
  sensitivity 8QN7 (type 1 CAA, single-chain deposit -> edge-exposed, excluded from main test)
  control    8BG0 (Arctic E22G)

Outputs in results_slab/:
  sasa_matrix.csv, selectivity_ranking.csv, epitope_annotation.csv,
  analysis_summary.txt, fig1_exposure_profile.png, fig2_selectivity_delta.png,
  fig3_heatmap.png, fig4_effect_size.png
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "sasa_out", "per_residue_sasa_slab.csv")
OUT = os.path.join(HERE, "results_slab")
os.makedirs(OUT, exist_ok=True)

PLAQUE = [("7Q4B", "Aβ42 type I (sAD)"), ("7Q4M", "Aβ42 type II (fAD)"),
          ("8EZD", "Aβ42 type A"), ("8EZE", "Aβ42 type B")]
VESSEL = [("8QN6", "Aβ40 type 2 (CAA)"), ("9WTW", "Aβ40 Flemish A21G"),
          ("8FF2", "Aβ40 CAA patient"), ("8FF3", "Aβ40 Dutch CAA"),
          ("8BG0", "Aβ40 Arctic E22G")]
SENS = [("8QN7", "Aβ40 type 1 (CAA)")]
CTRL = []
ALL = PLAQUE + VESSEL + SENS + CTRL

prof = {}
with open(SRC, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        prof.setdefault(row["pdb"], {})[int(row["resid"])] = float(row["sasa_rel"])

seq = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
positions = list(range(1, 43))

def vals(ids, p):
    return [prof[i][p] for i, _ in ids if p in prof[i]]

def stats(ids, p):
    v = vals(ids, p)
    return (float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, len(v)) if v else (np.nan, np.nan, 0)

# ---------- matrix ----------
mat = []
for p in positions:
    row = {"pos": p, "res": seq[p-1] if p <= 42 else ""}
    for s, _ in ALL:
        row[s] = round(prof[s][p], 3) if p in prof.get(s, {}) else ""
    mp, sp, np_ = stats(PLAQUE, p); mv, sv, nv = stats(VESSEL, p)
    row["plaque_mean"] = "" if np.isnan(mp) else round(mp, 3)
    row["plaque_sd"] = "" if np.isnan(mp) else round(sp, 3)
    row["vessel_mean"] = "" if np.isnan(mv) else round(mv, 3)
    row["vessel_sd"] = "" if np.isnan(mv) else round(sv, 3)
    if not np.isnan(mp) and not np.isnan(mv):
        row["delta"] = round(mp - mv, 3)
        pooled = np.sqrt((sp**2 + sv**2) / 2) if (sp + sv) > 0 else np.nan
        row["effect_size_d"] = round(float((mp - mv) / pooled), 2) if pooled and pooled > 0 else ""
    else:
        row["delta"] = ""; row["effect_size_d"] = ""
    row["n_plaque"] = np_; row["n_vessel"] = nv
    mat.append(row)

with open(os.path.join(OUT, "sasa_matrix.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(mat[0].keys())); w.writeheader(); w.writerows(mat)

rank = [r for r in mat if r["delta"] != ""]
rank.sort(key=lambda r: r["delta"], reverse=True)
with open(os.path.join(OUT, "selectivity_ranking.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rank[0].keys())); w.writeheader(); w.writerows(rank)

# ---------- epitope windows ----------
EPI = {"lecanemab/donanemab core 3-7": range(3, 8),
       "aducanumab core 2-7": range(2, 8),
       "N-terminal 1-16": range(1, 17),
       "mid-region 17-28": range(17, 29),
       "C-terminal 29-40": range(29, 41),
       "C-terminal 37-42": range(37, 43)}
epi_rows = []
for name, rng in EPI.items():
    pm = [stats(PLAQUE, p)[0] for p in rng]; vm = [stats(VESSEL, p)[0] for p in rng]
    pm = [x for x in pm if not np.isnan(x)]; vm = [x for x in vm if not np.isnan(x)]
    epi_rows.append({"window": name, "residues": f"{rng.start}-{rng.stop-1}",
                     "plaque_mean_relSASA": round(float(np.mean(pm)), 3) if pm else "",
                     "vessel_mean_relSASA": round(float(np.mean(vm)), 3) if vm else "",
                     "difference": round(float(np.mean(pm)-np.mean(vm)), 3) if pm and vm else ""})
with open(os.path.join(OUT, "epitope_annotation.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(epi_rows[0].keys())); w.writeheader(); w.writerows(epi_rows)

# ---------- summary ----------
deltas = np.array([r["delta"] for r in rank])
eff = np.array([r["effect_size_d"] for r in rank if r["effect_size_d"] != ""])
plaque_hi = [r for r in rank if r["delta"] >= 0.15]
vessel_hi = [r for r in rank if r["delta"] <= -0.15]
strong = [r for r in rank if r["effect_size_d"] != "" and abs(r["effect_size_d"]) >= 1.0]

def segs(rows):
    ps = sorted(r["pos"] for r in rows); out, cur = [], []
    for p in ps:
        if cur and p != cur[-1]+1: out.append((cur[0], cur[-1])); cur = []
        cur.append(p)
    if cur: out.append((cur[0], cur[-1]))
    return out

L = []
L.append("SASA EPITOPE-AVAILABILITY ANALYSIS — PLAQUE Aβ42 vs VESSEL Aβ40")
L.append("="*66)
L.append("Method: Shrake-Rupley (1.4 Å probe) on 5-layer fibril slabs centred on the")
L.append("most buried chain; identical slab thickness for every structure.")
L.append("")
L.append(f"positions with data on both sides: {len(deltas)}")
L.append(f"mean delta (plaque − vessel): {deltas.mean():+.3f}   median {np.median(deltas):+.3f}")
L.append(f"plaque-enriched, delta >= +0.15: {len(plaque_hi)}  {[r['pos'] for r in plaque_hi]}")
L.append(f"vessel-enriched, delta <= -0.15: {len(vessel_hi)}  {[r['pos'] for r in vessel_hi]}")
L.append(f"large effect size |d| >= 1.0: {len(strong)}  {[(r['pos'], r['effect_size_d']) for r in strong]}")
L.append("")
L.append(f"plaque-enriched segments: {segs(plaque_hi)}")
L.append(f"vessel-enriched segments: {segs(vessel_hi)}")
L.append("")
L.append("Known clinical epitope windows (mean relative SASA):")
for e in epi_rows:
    L.append(f"  {e['window']:<30} plaque={e['plaque_mean_relSASA']:<6} vessel={e['vessel_mean_relSASA']:<6} diff={e['difference']}")
L.append("")
L.append("Top 8 plaque-enriched positions:")
for r in rank[:8]:
    L.append(f"  {r['res']}{r['pos']:<3} plaque={r['plaque_mean']:.2f}±{r['plaque_sd']:.2f}  "
             f"vessel={r['vessel_mean']:.2f}±{r['vessel_sd']:.2f}  d={r['delta']:+.2f}  ES={r['effect_size_d']}")
L.append("")
L.append("Top 8 vessel-enriched positions:")
for r in rank[-8:][::-1]:
    L.append(f"  {r['res']}{r['pos']:<3} plaque={r['plaque_mean']:.2f}±{r['plaque_sd']:.2f}  "
             f"vessel={r['vessel_mean']:.2f}±{r['vessel_sd']:.2f}  d={r['delta']:+.2f}  ES={r['effect_size_d']}")
L.append("")
L.append("Sensitivity: 8QN7 (single-chain deposit) vs plaque, delta per position:")
s_d = [stats(SENS, p)[0]-stats(PLAQUE, p)[0] for p in positions if p in prof.get("8QN7", {})]
L.append(f"  mean delta vessel(8QN7) − plaque = {np.nanmean(s_d):+.3f}; "
         f"correlation with main vessel delta not computed (n=1 structure)")

txt = "\n".join(L)
open(os.path.join(OUT, "analysis_summary.txt"), "w", encoding="utf-8").write(txt+"\n")
print(txt)

# ---------- figures ----------
xs = [p for p in positions if not np.isnan(stats(PLAQUE, p)[0]) and not np.isnan(stats(VESSEL, p)[0])]
pm = [stats(PLAQUE, p)[0] for p in xs]; psd = [stats(PLAQUE, p)[1] for p in xs]
vm = [stats(VESSEL, p)[0] for p in xs]; vsd = [stats(VESSEL, p)[1] for p in xs]

fig, ax = plt.subplots(figsize=(13, 5))
ax.fill_between(xs, np.array(pm)-np.array(psd), np.array(pm)+np.array(psd), color="#c62828", alpha=0.15)
ax.fill_between(xs, np.array(vm)-np.array(vsd), np.array(vm)+np.array(vsd), color="#1565c0", alpha=0.15)
ax.plot(xs, pm, "-o", ms=3.5, color="#c62828", label="Parenchymal plaque Aβ42 (7Q4B, 7Q4M, 8EZD, 8EZE)")
ax.plot(xs, vm, "-s", ms=3.5, color="#1565c0", label="Vessel wall Aβ40 (8QN6, 9WTW)")
ax.set_xlabel("Aβ residue number"); ax.set_ylabel("Relative solvent accessibility")
ax.set_xticks(range(2, 42, 2)); ax.set_xlim(0.5, 42.5); ax.grid(alpha=0.25)
ax.legend(frameon=False, fontsize=9)
ax.set_title("Residue-level solvent exposure, plaque versus vessel, uniform 5-layer slabs", fontsize=11)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig1_exposure_profile.png"), dpi=220); plt.close()

fig, ax = plt.subplots(figsize=(13, 4.2))
ds = [stats(PLAQUE, p)[0]-stats(VESSEL, p)[0] for p in xs]
cols = ["#c62828" if d >= 0.15 else ("#1565c0" if d <= -0.15 else "#9e9e9e") for d in ds]
ax.bar(xs, ds, color=cols)
ax.axhline(0, color="k", lw=0.8); ax.axhline(0.15, color="#c62828", ls="--", lw=0.8)
ax.axhline(-0.15, color="#1565c0", ls="--", lw=0.8)
ax.set_xlabel("Aβ residue number"); ax.set_ylabel("Δ relative SASA (plaque − vessel)")
ax.set_xticks(range(2, 42, 2)); ax.grid(alpha=0.25, axis="y")
ax.set_title("Plaque-enriched (red) and vessel-enriched (blue) positions", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig2_selectivity_delta.png"), dpi=220); plt.close()

fig, ax = plt.subplots(figsize=(14, 3.6))
M = np.full((len(ALL), 42), np.nan)
for i, (s, _) in enumerate(ALL):
    for p in positions:
        if p in prof.get(s, {}): M[i, p-1] = prof[s][p]
im = ax.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=1)
ax.set_yticks(range(len(ALL))); ax.set_yticklabels([f"{s} {d}" for s, d in ALL], fontsize=8)
ax.set_xticks(range(0, 42, 2)); ax.set_xticklabels(range(1, 43, 2), fontsize=8)
ax.set_xlabel("Aβ residue number"); plt.colorbar(im, label="relative SASA", shrink=0.8)
ax.set_title("Per-structure accessibility matrix (5-layer slabs)", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig3_heatmap.png"), dpi=220); plt.close()

fig, ax = plt.subplots(figsize=(13, 4))
es = [stats(PLAQUE, p)[0]-stats(VESSEL, p)[0] for p in xs]
sd_p = [stats(PLAQUE, p)[1] for p in xs]; sd_v = [stats(VESSEL, p)[1] for p in xs]
pooled = [np.sqrt((a**2+b**2)/2) if (a+b) > 0 else np.nan for a, b in zip(sd_p, sd_v)]
eff = [e/pool if pool and not np.isnan(pool) and pool > 0 else 0 for e, pool in zip(es, pooled)]
cols = ["#c62828" if e >= 1 else ("#1565c0" if e <= -1 else "#bdbdbd") for e in eff]
ax.bar(xs, eff, color=cols)
ax.axhline(0, color="k", lw=0.8); ax.axhline(1, color="#c62828", ls="--", lw=0.8); ax.axhline(-1, color="#1565c0", ls="--", lw=0.8)
ax.set_xlabel("Aβ residue number"); ax.set_ylabel("effect size d")
ax.set_xticks(range(2, 42, 2)); ax.grid(alpha=0.25, axis="y")
ax.set_title("Between-compartment effect size per residue (|d| ≥ 1 highlighted)", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig4_effect_size.png"), dpi=220); plt.close()
print("\nfigures written to results_slab/")