"""Uniform-slab SASA: every structure is cut to the same 5-layer slab.

Assembly depth differs between entries (8 chains to 20 chains), and SASA of a
peptide depends on how many neighbours sit above and below it along the fibril
axis. To remove that, for each structure we
  1. compute the fibril axis as PC1 of all C-alpha coordinates,
  2. project chain centroids onto that axis and rank them,
  3. keep the chain with the most inter-chain contacts plus its two neighbours
     on each side (5 layers total),
  4. compute SASA for the central chain with those 5 layers as occluders.
Every number in the comparison then comes from an identically sized slab.
"""
import os, csv, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser

PROBE, NPTS = 1.4, 128
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
MAX_ASA = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLN":225,"GLU":223,
           "GLY":104,"HIS":224,"ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,
           "PRO":159,"SER":155,"THR":172,"TRP":285,"TYR":263,"VAL":174}

def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2*i/n); theta = np.pi*(1+5**0.5)*i
    return np.c_[np.cos(theta)*np.sin(phi), np.sin(theta)*np.sin(phi), np.cos(phi)]
SPHERE = fib_sphere(NPTS)

def build_grid(coords, cell=6.0):
    keys = np.floor(coords/cell).astype(int); grid = {}
    for idx, k in enumerate(map(tuple, keys)):
        grid.setdefault(k, []).append(idx)
    return grid, keys

def neighbours(coords, keys, grid, i, rmax):
    ci = keys[i]; cand = []
    for dx in (-1,0,1):
        for dy in (-1,0,1):
            for dz in (-1,0,1):
                cand.extend(grid.get((ci[0]+dx, ci[1]+dy, ci[2]+dz), ()))
    if not cand: return np.array([], dtype=int)
    cand = np.array(cand)
    return cand[np.linalg.norm(coords[cand]-coords[i], axis=1) < rmax]

def sasa_selected(coords, radii, mask):
    grid, keys = build_grid(coords)
    out = np.zeros(len(coords))
    for i in np.where(mask)[0]:
        ri = radii[i]+PROBE
        nb = neighbours(coords, keys, grid, i, ri+radii.max()+2*PROBE); nb = nb[nb != i]
        pts = coords[i] + SPHERE*ri
        if len(nb) == 0:
            out[i] = 4*np.pi*ri*ri; continue
        blocked = np.zeros(len(pts), dtype=bool)
        for k in nb:
            rj = radii[k]+PROBE
            blocked |= np.sum((pts-coords[k])**2, axis=1) < rj*rj
        out[i] = 4*np.pi*ri*ri*(1-blocked.mean())
    return out

TARGETS = {
    "7Q4B": ("plaque", "Aβ42 type I, sporadic AD"),
    "7Q4M": ("plaque", "Aβ42 type II, familial AD"),
    "8EZD": ("plaque", "Aβ42 type A, brain-seeded"),
    "8EZE": ("plaque", "Aβ42 type B, brain-seeded"),
    "8QN6": ("vessel", "Aβ40 type 2, leptomeningeal CAA"),
    "9WTW": ("vessel", "Aβ40 Flemish A21G, familial CAA"),
    "8FF2": ("vessel", "Aβ40 from a CAA patient"),
    "8FF3": ("vessel", "Aβ40 Dutch-type familial CAA (partial core 15-39)"),
    "8BG0": ("vessel", "Aβ40 Arctic E22G, vascular tropism"),
    "8QN7": ("vessel_sensitivity", "Aβ40 type 1, leptomeningeal CAA"),
}

HERE = os.path.dirname(os.path.abspath(__file__)); PARENT = os.path.dirname(HERE)
CIFDIR = os.path.join(PARENT, "002_structure_curation", "cif")
OUTDIR = os.path.join(HERE, "sasa_out"); os.makedirs(OUTDIR, exist_ok=True)
parser = MMCIFParser(QUIET=True)
rows, slab_log = [], []

for pdb, (group, desc) in TARGETS.items():
    st = parser.get_structure(pdb, os.path.join(CIFDIR, f"{pdb}_asm1.cif"))
    model = next(st.get_models())

    coords, radii, chs, resids, resnames = [], [], [], [], []
    ca = []
    for ch in model:
        for res in ch:
            if res.id[0] != " ": continue
            for at in res:
                if at.get_altloc() not in (" ", "A"): continue
                el = (at.element or "C").upper()
                coords.append(at.get_coord()); radii.append(RADII.get(el, 1.70))
                chs.append(ch.id); resids.append(res.id[1]); resnames.append(res.get_resname())
                if at.get_name() == "CA":
                    ca.append((ch.id, at.get_coord()))
    coords = np.array(coords); radii = np.array(radii)
    chs = np.array(chs); resids = np.array(resids); resnames = np.array(resnames)

    chains = sorted(set(chs))
    if len(chains) == 1:
        target = chains[0]; slab = [target]
    else:
        grid, keys = build_grid(coords)
        chidx = np.array([chains.index(c) for c in chs])
        contact = np.zeros(len(coords), dtype=int)
        for i in range(len(coords)):
            nb = neighbours(coords, keys, grid, i, 5.0)
            if len(nb): contact[i] = int((chidx[nb] != chidx[i]).sum())
        score = {c: contact[chs == c].mean() for c in chains}
        target = max(chains, key=lambda c: score[c])

        # fibril axis = PC1 of CA coordinates of the target chain region
        cas = np.array([p for _, p in ca])
        cas_c = cas - cas.mean(0)
        _, _, vt = np.linalg.svd(cas_c, full_matrices=False)
        axis = vt[0]
        cen = {c: np.mean([p for cc, p in ca if cc == c], axis=0) for c in chains}
        proj = {c: float(np.dot(cen[c] - np.mean([cen[x] for x in chains], axis=0), axis))
                for c in chains}
        order = sorted(chains, key=lambda c: proj[c])
        k = order.index(target)
        width = 5
        lo = min(max(0, k-2), max(0, len(order)-width))
        hi = min(len(order), lo+width)
        slab = order[lo:hi]

    mask = np.isin(chs, [target])
    occ = np.isin(chs, slab)
    c2, r2, ch2, re2, rn2 = coords[occ], radii[occ], chs[occ], resids[occ], resnames[occ]
    sasa = sasa_selected(c2, r2, np.isin(ch2, [target]))

    agg = {}
    for c, r, rn, s in zip(ch2, re2, rn2, sasa):
        if c != target:
            continue
        agg[(c, int(r), rn)] = agg.get((c, int(r), rn), 0.0) + s
    for (c, r, rn), s in agg.items():
        rows.append({"pdb": pdb, "group": group, "desc": desc, "chain": c,
                     "resid": r, "resname": rn, "sasa_abs": round(s, 2),
                     "sasa_rel": round(min(s/MAX_ASA.get(rn, 200.0), 1.5), 4)})
    slab_log.append({"pdb": pdb, "n_chains_total": len(chains), "central_chain": target,
                     "slab_chains": len(slab), "slab": ";".join(slab)})
    print(f"{pdb}: {len(chains)} chains -> slab of {len(slab)} centred on {target}")

with open(os.path.join(OUTDIR, "per_residue_sasa_slab.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(os.path.join(OUTDIR, "slab_log.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(slab_log[0].keys())); w.writeheader(); w.writerows(slab_log)
print(f"wrote {len(rows)} residue records")