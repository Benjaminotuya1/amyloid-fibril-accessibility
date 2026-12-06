"""Robustness checks for the 9-13 candidate epitope and entry identity verification."""
import os, csv, json, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results_slab")
SASA = os.path.join(HERE, "sasa_out", "per_residue_sasa_slab.csv")

sasa = {}
for r in csv.DictReader(open(SASA, encoding="utf-8")):
    sasa.setdefault(r["pdb"], {})[int(r["resid"])] = float(r["sasa_rel"])

PLAQUE = ["7Q4B", "7Q4M", "8EZD", "8EZE"]
VESSEL = ["8QN6", "9WTW", "8FF2", "8FF3", "8BG0"]

L = []
L.append("ROBUSTNESS OF THE 9-13 CANDIDATE EPITOPE")
L.append("="*55)
L.append("Per-structure relative SASA, N-terminal candidate zone (positions 8-14)")
hdr = "pos  " + "  ".join(f"{p:>6}" for p in PLAQUE + VESSEL)
L.append(hdr)
for pos in range(8, 15):
    line = f"{pos:<4} "
    for pdb in PLAQUE + VESSEL:
        v = sasa.get(pdb, {}).get(pos)
        line += f"  {v:>6.2f}" if v is not None else "     n/a"
    L.append(line)

L.append("")
L.append("Per-structure relative SASA, C-terminal decoy zone (positions 33-40)")
L.append(hdr)
for pos in range(33, 41):
    line = f"{pos:<4} "
    for pdb in PLAQUE + VESSEL:
        v = sasa.get(pdb, {}).get(pos)
        line += f"  {v:>6.2f}" if v is not None else "     n/a"
    L.append(line)

L.append("")
L.append("Leave-one-out on the plaque side (does any single entry flip the sign?)")
for drop in PLAQUE:
    keep = [p for p in PLAQUE if p != drop]
    deltas = []
    for pos in range(9, 14):
        a = [sasa[p][pos] for p in keep if pos in sasa.get(p, {})]
        b = [sasa[p][pos] for p in VESSEL if pos in sasa.get(p, {})]
        if a and b:
            deltas.append(np.mean(a) - np.mean(b))
    L.append(f"  without {drop}: mean Δ(9-13) = {np.mean(deltas):+.3f}, all positive = {all(d > 0 for d in deltas)}")

L.append("")
L.append("Leave-one-out on the vessel side")
for drop in VESSEL:
    keep = [p for p in VESSEL if p != drop]
    deltas = []
    for pos in range(9, 14):
        a = [sasa[p][pos] for p in PLAQUE if pos in sasa.get(p, {})]
        b = [sasa[p][pos] for p in keep if pos in sasa.get(p, {})]
        if a and b:
            deltas.append(np.mean(a) - np.mean(b))
    L.append(f"  without {drop}: mean Δ(9-13) = {np.mean(deltas):+.3f}, all positive = {all(d > 0 for d in deltas)}")

# identity check on 9WTW
try:
    req = urllib.request.Request("https://data.rcsb.org/rest/v1/core/entry/9WTW",
                                 headers={"User-Agent": "check/1.0"})
    d = json.loads(urllib.request.urlopen(req, timeout=40).read().decode())
    L.append("")
    L.append("9WTW identity check")
    L.append(f"  title: {d.get('struct',{}).get('title')}")
    L.append(f"  resolution: {d.get('rcsb_entry_info',{}).get('resolution_combined')}")
    L.append(f"  released: {d.get('rcsb_accession_info',{}).get('initial_release_date')}")
    cit = d.get("rcsb_primary_citation", {}) or {}
    L.append(f"  citation: {cit.get('title')} — {cit.get('journal_abbrev')} {cit.get('year')}")
except Exception as e:
    L.append(f"9WTW check failed: {e}")

txt = "\n".join(L)
open(os.path.join(OUT, "robustness_check.txt"), "w", encoding="utf-8").write(txt+"\n")
print(txt)