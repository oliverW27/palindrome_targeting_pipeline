import numpy as np, glob
from Bio.PDB.MMCIFParser import MMCIFParser

# name: (dbd_start, dbd_end, cat_start, cat_end)  -- 1-based residue numbers
DOM = {
    "ISBma2": (16, 113, 325, 443), # IS1182
    "IS1351": (140, 186, 192, 360), # IS3
    "IS3F": (155, 205, 227, 390), # IS3
    "IS1397":(210,253, 281, 441), # IS3
    "ISSpn11": (205, 261, 283, 441) #IS3
}

p = MMCIFParser(QUIET=True)

def axis(X):
    X = X - X.mean(0)
    return np.linalg.svd(X)[2][0]

for f in sorted(glob.glob("cifs/*.cif")):
    name = f.rsplit("/",1)[-1].replace(".cif","")
    print(name)
    if name not in DOM: continue
    a, b, c, d = DOM[name]
    ch = next(p.get_structure(name, f).get_chains())
    ca = {r.id[1]: r["CA"].coord for r in ch if "CA" in r}

    D = np.array([ca[i] for i in range(a, b+1) if i in ca])
    C = np.array([ca[i] for i in range(c, d+1) if i in ca])
    A = np.array(list(ca.values()))

    dist = np.linalg.norm(D.mean(0) - C.mean(0))
    rg   = np.sqrt(((A - A.mean(0))**2).sum(1).mean())
    ang  = np.degrees(np.arccos(abs(np.dot(axis(D), axis(C)))))

    print(f"{name}\t{dist:.1f}\t{rg:.1f}\t{dist/rg:.3f}\t{ang:.1f}")
