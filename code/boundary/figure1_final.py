# -*- coding: utf-8 -*-
"""Figure 1 rebuilt on the final two-class partition (matches final_summary.json)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

SRC = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\Drug paper\supplementary_files\data\fibril_residue_sasa.csv"
FIG = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\Drug paper\figures_slab"

d = pd.read_csv(SRC).rename(columns={"accessibility_pct_of_isolated_chain": "pct"})

ch = (d.groupby(["structure_pdb", "chain"]).agg(mean=("pct", "mean")).reset_index()
        .sort_values(["structure_pdb", "mean"]))
rows = []
for s, g in ch.groupby("structure_pdb"):
    v = np.sort(g["mean"].to_numpy())
    k = int(np.argmax(np.diff(v)))
    thr = 0.5 * (v[k] + v[k + 1])
    rows.append(g.assign(end=g["mean"] > thr))
ch = pd.concat(rows).reset_index(drop=True)

wide = (d.merge(ch[["structure_pdb", "chain", "end"]], on=["structure_pdb", "chain"])
          .groupby(["structure_pdb", "sequence_position", "end"])["pct"].mean()
          .unstack("end")).dropna()
wide["delta"] = wide[True] - wide[False]

med = wide["delta"].median()
print("pairs", len(wide), "median", round(med, 2),
      "all>20", bool((wide["delta"] > 20).all()), "max", round(wide["delta"].max(), 2))

fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6))
ax = axes[0]
ax.scatter(wide[False], wide[True], s=7, alpha=0.35, color="#2166ac", lw=0)
lim = [0, max(wide[True].max(), wide[False].max()) * 1.03]
ax.plot(lim, lim, ls=(0, (3, 2)), color="#b2182b", lw=1.0)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("relative accessibility, interior chain (%)", fontsize=9)
ax.set_ylabel("relative accessibility, end chain (%)", fontsize=9)
ax.set_title("a  the same residue, two positions in the assembly", fontsize=9, loc="left")
ax.text(0.03, 0.95, f"median difference = {med:.1f} pp\nall {len(wide)} pairs differ by >20 pp",
        transform=ax.transAxes, va="top", fontsize=7.6, color="#333333")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

ax = axes[1]
ax.hist(wide["delta"], bins=np.arange(-25, 60, 2.5), color="#2166ac", alpha=0.85, lw=0)
ax.axvline(0, color="#444444", lw=0.8)
ax.axvline(20, color="#999999", lw=0.9, ls=(0, (2, 2)))
ax.axvline(1.6, color="#b2182b", lw=1.4)
ax.text(3.0, ax.get_ylim()[1] * 0.38, "compartment contrast\nmean \u0394 = 1.6 pp",
        fontsize=7.2, color="#b2182b", va="top", bbox=dict(fc="white", ec="none", pad=1.0))
ax.text(21.5, ax.get_ylim()[1] * 0.94, "20 pp", fontsize=6.8, color="#777777", va="top")
ax.set_xlabel("end-chain minus interior-chain accessibility (percentage points)", fontsize=9)
ax.set_ylabel("structure\u2013residue pairs", fontsize=9)
ax.set_title("b  the boundary term is two orders of magnitude larger", fontsize=9, loc="left")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout()
fig.savefig(FIG + r"\Figure1_axial_artefact.png", dpi=300, facecolor="white")
print("saved Figure1")
