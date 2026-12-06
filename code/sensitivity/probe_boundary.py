"""Probe-radius sensitivity, corrected: per-residue sums, positions reindexed 1..N."""
import os, sys, csv, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser

RADII={"C":1.70,"N":1.55,"O":1.52,"S":1.80}
NPTS=240
def fib_sphere(n):
    i=np.arange(n)+0.5
    phi=np.arccos(1-2*i/n); th=np.pi*(1+5**0.5)*i
    return np.c_[np.cos(th)*np.sin(phi),np.sin(th)*np.sin(phi),np.cos(phi)]
SPHERE=fib_sphere(NPTS)

def build_grid(coords,cell=6.0):
    keys=np.floor(coords/cell).astype(int); grid={}
    for idx,k in enumerate(map(tuple,keys)):
        grid.setdefault(k,[]).append(idx)
    return grid,keys

def neighbours(coords,keys,grid,i,rmax):
    ci=keys[i]; cand=[]
    for dx in (-1,0,1):
        for dy in (-1,0,1):
            for dz in (-1,0,1):
                cand.extend(grid.get((ci[0]+dx,ci[1]+dy,ci[2]+dz),()))
    if not cand: return np.array([],dtype=int)
    cand=np.array(cand)
    return cand[np.linalg.norm(coords[cand]-coords[i],axis=1)<rmax]

def sasa(coords,radii,probe):
    grid,keys=build_grid(coords); out=np.zeros(len(coords))
    rmax=radii.max()+2*probe
    for i in range(len(coords)):
        ri=radii[i]+probe
        nb=neighbours(coords,keys,grid,i,ri+rmax); nb=nb[nb!=i]
        pts=coords[i]+SPHERE*ri
        if len(nb)==0: out[i]=4*np.pi*ri*ri; continue
        b=np.zeros(len(pts),dtype=bool)
        for k in nb:
            rj=radii[k]+probe
            b|=np.sum((pts-coords[k])**2,axis=1)<rj*rj
        out[i]=4*np.pi*ri*ri*(1-b.mean())
    return out

CIFDIR=r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\cif"
OUT=r"C:\Users\otuya\AppData\Local\Doubao\User Data\Default\.doubao\agent_mode\workspace\probe_boundary.csv"
PROBES=[1.2,1.4,1.6]
TARGETS=["2M4J","6SHS","7Q4B","7Q4M","8FF2","8FF3"]

parser=MMCIFParser(QUIET=True)
rows=[]
for pdb in TARGETS:
    t0=time.time()
    st=parser.get_structure(pdb,os.path.join(CIFDIR,f"{pdb}.cif"))
    model=next(st.get_models())
    coords,radii,chs,key=[],[],[],[]
    for ch in model:
        for res in ch:
            if res.id[0]!=" ": continue
            for at in res:
                if at.get_altloc() not in (" ","A"): continue
                el=(at.element or "C").upper()
                coords.append(at.get_coord()); radii.append(RADII.get(el,1.70))
                chs.append(ch.id); key.append(f"{ch.id}:{int(res.id[1])}")
    coords=np.array(coords); radii=np.array(radii)
    chs=np.array(chs); key=np.array(key)
    chains=sorted(set(chs))
    for probe in PROBES:
        all_s=sasa(coords,radii,probe)
        for c in chains:
            m=chs==c
            iso=sasa(coords[m],radii[m],probe)
            agg_f={}; agg_i={}
            for k,f,i2 in zip(key[m],all_s[m],iso):
                agg_f[k]=agg_f.get(k,0.0)+f; agg_i[k]=agg_i.get(k,0.0)+i2
            ks=sorted(agg_f,key=lambda s:int(s.split(":")[1]))
            for pos,k in enumerate(ks,start=1):
                rows.append({"structure_pdb":pdb,"probe":probe,"chain":c,"sequence_position":pos,
                             "fibril_sasa_A2":round(agg_f[k],2),"isolated_sasa_A2":round(agg_i[k],2),
                             "accessibility_pct":round(min(agg_f[k]/max(agg_i[k],1e-6)*100,200),3)})
        print(f"  {pdb} probe {probe}",flush=True)
    print(f"{pdb} done {time.time()-t0:.0f}s chains={len(chains)}",flush=True)

with open(OUT+".part","w",newline="",encoding="utf-8") as f:
    wr=csv.DictWriter(f,fieldnames=["structure_pdb","probe","chain","sequence_position",
                                    "fibril_sasa_A2","isolated_sasa_A2","accessibility_pct"])
    wr.writeheader(); wr.writerows(rows)
os.replace(OUT+".part",OUT)
print("wrote",OUT,len(rows))
