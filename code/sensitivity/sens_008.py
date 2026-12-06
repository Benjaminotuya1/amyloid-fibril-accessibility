"""Sensitivity of the plaque-vs-vessel comparison to three arbitrary choices:
slab width (3/5/7 layers), probe radius (1.2/1.4/1.6 A) and sphere-point
density (128/240 points). Same machinery as compute_sasa_slab.py.
"""
import os, csv, sys, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
MAX_ASA = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLN":225,"GLU":223,
           "GLY":104,"HIS":224,"ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,
           "PRO":159,"SER":155,"THR":172,"TRP":285,"TYR":263,"VAL":174}

def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2*i/n); theta = np.pi*(1+5**0.5)*i
    return np.c_[np.cos(theta)*np.sin(phi), np.sin(theta)*np.sin(phi), np.cos(phi)]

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

def sasa_selected(coords, radii, mask, probe, sphere):
    grid, keys = build_grid(coords)
    out = np.zeros(len(coords))
    rmax = radii.max()+2*probe
    for i in np.where(mask)[0]:
        ri = radii[i]+probe
        nb = neighbours(coords, keys, grid, i, ri+rmax); nb = nb[nb != i]
        pts = coords[i] + sphere*ri
        if len(nb) == 0:
            out[i] = 4*np.pi*ri*ri; continue
        blocked = np.zeros(len(pts), dtype=bool)
        for k in nb:
            rj = radii[k]+probe
            blocked |= np.sum((pts-coords[k])**2, axis=1) < rj*rj
        out[i] = 4*np.pi*ri*ri*(1-blocked.mean())
    return out

TARGETS = {"7Q4B":"plaque","7Q4M":"plaque","8EZD":"plaque","8EZE":"plaque",
           "8QN6":"vessel","9WTW":"vessel","8FF2":"vessel","8FF3":"vessel",
           "8BG0":"vessel","8QN7":"sensitivity"}

HERE = r"C:\Users\otuya\OneDrive\Documents\001_manuscrip writing\008_VascularSparing_Abeta_PeptideDesign\003_md_epitope_analysis"
CIFDIR = os.path.join(os.path.dirname(HERE), "002_structure_curation", "cif")
OUT = os.path.join(HERE, "sasa_out", "sensitivity_long.csv")

SETTINGS = [("w3_p14_n128","w",3,1.4,128),("w5_p14_n128","w",5,1.4,128),
            ("w7_p14_n128","w",7,1.4,128),("w5_p12_n128","p",5,1.2,128),
            ("w5_p16_n128","p",5,1.6,128),("w5_p14_n240","n",5,1.4,240)]

parser = MMCIFParser(QUIET=True)
rows=[]
only = sys.argv[1:] if len(sys.argv)>1 else list(TARGETS)
for pdb in only:
    t0=time.time()
    st = parser.get_structure(pdb, os.path.join(CIFDIR, f"{pdb}_asm1.cif"))
    model = next(st.get_models())
    coords, radii, chs, resids, resnames, ca = [],[],[],[],[],[]
    for ch in model:
        for res in ch:
            if res.id[0] != " ": continue
            for at in res:
                if at.get_altloc() not in (" ", "A"): continue
                el=(at.element or "C").upper()
                coords.append(at.get_coord()); radii.append(RADII.get(el,1.70))
                chs.append(ch.id); resids.append(res.id[1]); resnames.append(res.get_resname())
                if at.get_name()=="CA": ca.append((ch.id, at.get_coord()))
    coords=np.array(coords); radii=np.array(radii)
    chs=np.array(chs); resids=np.array(resids); resnames=np.array(resnames)
    chains=sorted(set(chs))
    if len(chains)==1:
        target=chains[0]; order=chains
    else:
        grid,keys=build_grid(coords)
        chidx=np.array([chains.index(c) for c in chs])
        contact=np.zeros(len(coords),dtype=int)
        for i in range(len(coords)):
            nb=neighbours(coords,keys,grid,i,5.0)
            if len(nb): contact[i]=int((chidx[nb]!=chidx[i]).sum())
        score={c:contact[chs==c].mean() for c in chains}
        target=max(chains,key=lambda c:score[c])
        cas=np.array([p for _,p in ca]); cas_c=cas-cas.mean(0)
        _,_,vt=np.linalg.svd(cas_c,full_matrices=False); axis=vt[0]
        cen={c:np.mean([p for cc,p in ca if cc==c],axis=0) for c in chains}
        mid=np.mean([cen[x] for x in chains],axis=0)
        proj={c:float(np.dot(cen[c]-mid,axis)) for c in chains}
        order=sorted(chains,key=lambda c:proj[c])
    k=order.index(target)
    for name,kind,width,probe,npts in SETTINGS:
        if kind=="w":
            w=width
        else:
            w=5
        lo=min(max(0,k-(w//2)), max(0,len(order)-w)); hi=min(len(order),lo+w)
        slab=order[lo:hi]
        occ=np.isin(chs,slab)
        c2,r2,ch2,re2,rn2=coords[occ],radii[occ],chs[occ],resids[occ],resnames[occ]
        sasa=sasa_selected(c2,r2,np.isin(ch2,[target]),probe,fib_sphere(npts))
        agg={}
        for c,r,rn,s in zip(ch2,re2,rn2,sasa):
            if c!=target: continue
            agg[(int(r),rn)]=agg.get((int(r),rn),0.0)+s
        for (r,rn),s in agg.items():
            rows.append({"pdb":pdb,"group":TARGETS[pdb],"setting":name,"resid":r,
                         "resname":rn,"sasa_rel":round(min(s/MAX_ASA.get(rn,200.0),1.5),4)})
    print(f"{pdb} done in {time.time()-t0:.0f}s", flush=True)

os.makedirs(os.path.dirname(OUT),exist_ok=True)
with open(OUT,"w",newline="",encoding="utf-8") as f:
    wr=csv.DictWriter(f,fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
print("wrote",OUT,len(rows))
