# -*- coding: utf-8 -*-
"""Final analysis: discrete end-chain class, paired residue comparison, size decomposition."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

SRC = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\Drug paper\supplementary_files\data\fibril_residue_sasa.csv"
FIG = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\Drug paper\figures_slab"
OUT = r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\slab_analysis"

d = pd.read_csv(SRC).rename(columns={"accessibility_pct_of_isolated_chain": "pct"})

# ---- chain-level means and the two clusters (1-D, gap separated)
ch = (d.groupby(["structure_pdb", "chain"])
        .agg(mean=("pct", "mean"), zone=("chain_zone", "first")).reset_index())
ch = ch.sort_values(["structure_pdb", "mean"])
rows = []
for s, g in ch.groupby("structure_pdb"):
    v = np.sort(g["mean"].to_numpy())
    gaps = np.diff(v)
    k = int(np.argmax(gaps))          # largest gap separates the modes
    thr = 0.5 * (v[k] + v[k + 1])
    g = g.assign(end=g["mean"] > thr, threshold=thr, gap=float(gaps[k]))
    rows.append(g)
ch = pd.concat(rows).reset_index(drop=True)
print(ch.groupby(["structure_pdb", "end"]).size())

# the partition is stable for any threshold inside the empty interval
stab = []
for s, g in ch.groupby("structure_pdb"):
    lo, hi = g.loc[g.end, "mean"].min(), g.loc[~g.end, "mean"].max()
    stab.append((s, float(hi), float(lo), float(lo - hi)))

# ---- per structure summary
tab = []
for s, g in ch.groupby("structure_pdb"):
    dsub = d[d.structure_pdb == s].merge(g[["chain", "end"]], on="chain")
    interior = dsub[~dsub.end]["pct"].mean()
    endm = dsub[dsub.end]["pct"].mean()
    n = len(g)
    ne = int(g.end.sum())
    naive = dsub["pct"].mean()
    f = ne / n
    tab.append(dict(structure=s, n_chains=n, n_end=ne, f_end=f,
                    interior_mean=float(interior), end_mean=float(endm),
                    delta=float(endm - interior), surcharge=float(f * (endm - interior)),
                    all_chain_mean=float(naive),
                    interior_sd=float(dsub[~dsub.end].groupby("sequence_position")["pct"].mean().std()),
                    n_zone_terminal=int((g.zone == "terminal").sum())))
tab = pd.DataFrame(tab).sort_values("structure")
tab["rank_interior"] = tab["interior_mean"].rank(ascending=False).astype(int)
tab["rank_all"] = tab["all_chain_mean"].rank(ascending=False).astype(int)
print(tab.round(2).to_string(index=False))

# ---- paired comparison at the residue level
wide = (d.merge(ch[["structure_pdb", "chain", "end"]], on=["structure_pdb", "chain"])
          .groupby(["structure_pdb", "sequence_position", "end"])["pct"].mean()
          .unstack("end"))
wide = wide.dropna()
wide["delta"] = wide[True] - wide[False]
w = stats.wilcoxon(wide[True], wide[False])
res = dict(
    n_pairs=int(len(wide)),
    median_delta=float(wide["delta"].median()),
    mean_delta=float(wide["delta"].mean()),
    p90_delta=float(wide["delta"].quantile(0.9)),
    max_delta=float(wide["delta"].max()),
    frac_positive=float((wide["delta"] > 0).mean()),
    frac_gt20=float((wide["delta"] > 20).mean()),
    median_ratio=float((wide[True] / wide[False]).median()),
    wilcoxon_p=float(w.pvalue),
    end_mean_all=float(wide[True].mean()), interior_mean_all=float(wide[False].mean()),
)
print(json.dumps(res, indent=2))
tab.to_csv(OUT + r"\final_structure_table.csv", index=False)
ch.to_csv(OUT + r"\chain_classes.csv", index=False)
with open(OUT + r"\final_summary.json", "w") as f:
    json.dump(dict(res=res, stability=stab, table=tab.to_dict("records")), f, indent=2)

# ---------------------------------------------------------------- figure 2
order = ["2M4J", "6SHS", "7Q4B", "7Q4M", "8FF2", "8FF3"]
fig, ax = plt.subplots(figsize=(9.0, 3.9))
xpos = 0
ticks, labels = [], []
for s in order:
    g = ch[ch.structure_pdb == s].sort_values("mean").reset_index(drop=True)
    m = g["end"].to_numpy(dtype=bool)
    xs = np.arange(len(g)) + xpos
    ax.vlines(xs, 0, g["mean"], color="#cccccc", lw=0.7, zorder=1)
    ax.scatter(xs[m], g.loc[m, "mean"].to_numpy(), s=46, color="#b2182b", zorder=3,
               label="chain at an assembly end" if s == order[0] else None)
    ax.scatter(xs[~m], g.loc[~m, "mean"].to_numpy(), s=46, color="#2166ac", zorder=3,
               label="interior chain" if s == order[0] else None)
    zt = [i for i in range(len(g)) if g.loc[i, "zone"] == "terminal"]
    xs_map = dict(zip(g.index, xs))
    ax.scatter([xs_map[i] for i in zt], [g.loc[i, "mean"] for i in zt], s=150, facecolors="none",
               edgecolors="#333333", lw=0.9, zorder=4,
               label="annotated terminal in the\ndeposited atlas" if s == order[0] else None)
    ticks.append(xpos + (len(g) - 1) / 2)
    labels.append(f"{s}\n{int(m.sum())}/{len(g)}")
    xpos += len(g) + 1.2
ax.set_xticks(ticks)
ax.set_xticklabels(labels, fontsize=8)
ax.set_xlabel("entry (chains at an end / all chains)", fontsize=9)
ax.set_ylabel("mean relative accessibility of the chain (%)", fontsize=9)
ax.set_ylim(0, 72)
ax.legend(frameon=False, fontsize=7.5, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(FIG + r"\Figure2_two_classes.png", dpi=300, facecolor="white")
plt.close(fig)
print("figure 2 written")
