"""Gaussian network model (GNM) flexibility of the same 5-layer slabs.

Static SASA says what is on the surface. It does not say whether that surface is
rigid or floppy. A floppy stretch is a poor epitope (no defined paratope fit) or a
transient one. GNM (Tirion 1996; Bahar et al. 1997) gives the mean-square
fluctuation of every residue from the low-frequency modes of an elastic network,
which is the standard cheap substitute for MD RMSF.

Output: sasa_out/gnm_flexibility.csv  (pdb, resid, msf_raw, msf_norm)
"""
import os, csv, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa

CUTOFF = 10.0
HERE = os.path.dirname(os.path.abspath(__file__)); PARENT = os.path.dirname(HERE)
CIFDIR = os.path.join(PARENT, "002_structure_curation", "cif")
OUTDIR = os.path.join(HERE, "sasa_out")

# identical slab selection rule as compute_sasa_slab.py
TARGETS = ["7Q4B", "7Q4M", "8EZD", "8EZE", "8QN6", "8QN7", "8BG0", "9WTW", "8FF2", "8FF3"]


def build_grid(coords, cell=6.0):
    keys = np.floor(coords/cell).astype(int); grid = {}
    for idx, k in enumerate(map(tuple, keys)):
        grid.setdefault(k, []).append(idx)
    return grid, keys


def neighbours(coords, keys, grid, i, rmax):
    ci = keys[i]; cand = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                cand.extend(grid.get((ci[0]+dx, ci[1]+dy, ci[2]+dz), ()))
    if not cand: return np.array([], dtype=int)
    cand = np.array(cand)
    return cand[np.linalg.norm(coords[cand]-coords[i], axis=1) < rmax]


parser = MMCIFParser(QUIET=True)
rows, log = [], []

for pdb in TARGETS:
    st = parser.get_structure(pdb, os.path.join(CIFDIR, f"{pdb}_asm1.cif"))
    model = next(st.get_models())

    # CA atoms only
    rec = []  # (chain, resid, resname, coord)
    for ch in model:
        for res in ch:
            if res.id[0] != " " or not is_aa(res.get_resname(), standard=False):
                continue
            if "CA" in res:
                rec.append((ch.id, res.id[1], res.get_resname(), res["CA"].get_coord()))
    chains = sorted({r[0] for r in rec})

    # slab choice: replicate the geometry of the SASA script
    coords = np.array([r[3] for r in rec])
    grid, keys = build_grid(coords)
    chidx = np.array([chains.index(c) for c, _, _, _ in rec])
    contact = np.zeros(len(coords), dtype=int)
    for i in range(len(coords)):
        nb = neighbours(coords, keys, grid, i, 5.0)
        if len(nb): contact[i] = int((chidx[nb] != chidx[i]).sum())
    score = {c: contact[chidx == chains.index(c)].mean() for c in chains}
    target = max(chains, key=lambda c: score[c])
    if len(chains) == 1:
        slab = [target]
    else:
        cas = coords - coords.mean(0)
        _, _, vt = np.linalg.svd(cas, full_matrices=False)
        axis = vt[0]
        cen = {c: coords[chidx == chains.index(c)].mean(0) for c in chains}
        mu = np.mean([cen[c] for c in chains], axis=0)
        proj = {c: float(np.dot(cen[c]-mu, axis)) for c in chains}
        order = sorted(chains, key=lambda c: proj[c])
        k = order.index(target)
        width = 5
        lo = min(max(0, k-2), max(0, len(order)-width))
        slab = order[lo:min(len(order), lo+width)]

    sel = [(c, r, n, p) for (c, r, n, p) in rec if c in slab]
    X = np.array([s[3] for s in sel])
    n = len(X)
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    A = ((D < CUTOFF) & (D > 0)).astype(float)

    # connect any disconnected components by their closest atom pair
    # (a slab must be one elastic body; isolated chains would give infinite MSF)
    from collections import deque
    adj = [np.where(A[i] > 0)[0] for i in range(n)]
    comp = -np.ones(n, dtype=int); cid = 0
    for s0 in range(n):
        if comp[s0] >= 0: continue
        q = deque([s0]); comp[s0] = cid
        while q:
            u = q.popleft()
            for v in adj[u]:
                if comp[v] < 0:
                    comp[v] = cid; q.append(v)
        cid += 1
    if cid > 1:
        for k in range(1, cid):
            a = np.where(comp == 0)[0]; b = np.where(comp == k)[0]
            sub = D[np.ix_(a, b)]
            i, j = np.unravel_index(np.argmin(sub), sub.shape)
            A[a[i], b[j]] = A[b[j], a[i]] = 1.0

    G = np.diag(A.sum(1)) - A
    # eigen-decomposition: MSF_i = sum_{k>=2} (1/lambda_k) * u_k(i)^2
    w, v = np.linalg.eigh(G)
    order = np.argsort(w); w = w[order]; v = v[:, order]
    keep = w > 1e-6 * max(w.max(), 1.0)
    inv = np.where(keep, 1.0 / np.where(keep, w, 1.0), 0.0)
    msf = (v**2) @ inv
    msf = msf / msf.mean()
    n_modes = int(keep.sum())

    out = [(c, r, m) for (c, r, nm, _), m in zip(sel, msf) if c == target]
    norm = np.array([m for _, _, m in out]); norm = norm/norm.mean()
    for (c, r, _), m0, m1 in zip(out, [m for _, _, m in out], norm):
        rows.append({"pdb": pdb, "chain": c, "resid": r,
                     "msf_raw": round(float(m0), 4), "msf_norm": round(float(m1), 4)})
    log.append({"pdb": pdb, "slab_chains": len(slab), "n_nodes": n, "cutoff_A": CUTOFF,
                "components_bridged": cid-1, "modes_used": n_modes})
    print(f"{pdb}: slab {len(slab)} chains, {n} CA nodes, {cid-1} components bridged, mean MSF {msf.mean():.3f}")

with open(os.path.join(OUTDIR, "gnm_flexibility.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(f"wrote {len(rows)} flexibility records")