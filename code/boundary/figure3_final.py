# -*- coding: utf-8 -*-
"""Figure 3: decomposition of the all-chain mean using the discrete chain classes."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\slab_analysis"
FIG = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\Drug paper\figures_slab"

t = pd.read_csv(OUT + r"\final_structure_table.csv").sort_values("all_chain_mean")
t["surcharge_calc"] = t["f_end"] * (t["end_mean"] - t["interior_mean"])

fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.7))

ax = axes[0]
x = np.arange(len(t))
ax.bar(x, t["interior_mean"], width=0.62, color="#2166ac", label="interior chains (the fibril)")
ax.bar(x, t["surcharge"], width=0.62, bottom=t["interior_mean"], color="#d98c00",
       label="end-chain surcharge (the cut)")
ax.axhline(t["interior_mean"].max(), color="#2166ac", lw=0.7, ls=(0, (4, 3)))
ax.axhline(t["interior_mean"].min(), color="#2166ac", lw=0.7, ls=(0, (4, 3)))
ax.set_xticks(x)
ax.set_xticklabels([f"{s}\n{int(a)}/{int(b)}" for s, a, b in
                    zip(t["structure"], t["n_end"], t["n_chains"])], fontsize=7.5)
ax.set_xlabel("entry (chains at an end / all chains)", fontsize=8.5)
ax.set_ylabel("mean relative accessibility (%)", fontsize=9)
ax.set_title("a  the all-chain mean is interior plus surcharge", fontsize=9, loc="left")
ax.set_ylim(0, 46)
ax.legend(frameon=False, fontsize=7.2, loc="upper left")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)

ax = axes[1]
ri = dict(zip(t["structure"], t["rank_interior"]))
ra = dict(zip(t["structure"], t["rank_all"]))
for s in t["structure"]:
    ax.plot([0, 1], [ri[s], ra[s]], color="#7f7f7f", lw=0.9, marker="o", ms=4)
    ax.annotate(s, (1.03, ra[s]), fontsize=7, va="center", color="#444444")
    ax.annotate(s, (-0.03, ri[s]), fontsize=7, va="center", ha="right", color="#444444")
ax.set_xlim(-0.45, 1.45)
ax.set_xticks([0, 1])
ax.set_xticklabels(["interior chains", "all chains"], fontsize=9)
ax.set_ylabel("rank by apparent exposure (1 = most exposed)", fontsize=8.5)
ax.invert_yaxis()
ax.set_title("b  the ranking of entries changes", fontsize=9, loc="left")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)

fig.tight_layout()
fig.savefig(FIG + r"\Figure3_size_effect.png", dpi=300, facecolor="white")
plt.close(fig)
print(t[["structure", "interior_mean", "surcharge", "all_chain_mean", "surcharge_calc"]].round(2).to_string(index=False))
