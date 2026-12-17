"""Load the MTBLS700 stool volatile table and cluster it."""
import csv, re
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parent.parent
# Undetected compounds are filled with values near 1e-8; real signal starts near 1e-4.
FLOOR = 1e-6
# Column bleed, plasticisers, solvents and derivatisation artefacts: not from the stool.
ARTEFACT = re.compile(r"silox|silyl|TMS|phthal|Benzenedicarboxylic|Tributyl phosphate|_unknown|Oxime-|"
                      r"Carbon dioxide|diisobutyrate|fluoro|chloro|bromo|Xylene|Styrene|Toluene|^Benzene$|Ethylbenzene|Mesitylene", re.I)
ODOR = {  # compound -> fart chart class
    "p-Cresol": "Barnyard", "Phenol, 4-ethyl-": "Barnyard", "Phenol": "Barnyard",
    "Indole": "Mothball",
    "Methanethiol": "Crisper Drawer", "Dimethyl trisulfide": "Crisper Drawer",
    "Ethyl methyl disulfide": "Crisper Drawer", "S-Methyl 3-methylbutanethioate": "Crisper Drawer",
    "Disulfide, methyl 2-propenyl": "Allium",
    "Butanoic acid, 3-methyl-": "Gym Sock", "Butanoic acid, 2-methyl-": "Gym Sock", "Propanoic acid, 2-methyl-": "Gym Sock",
    "Butyric acid": "Parmesan", "Hexanoic acid": "Parmesan",
    "Acetic acid": "Pickle", "Propionic acid": "Pickle",
    "Methylamine, N,N-dimethyl-": "Low Tide",
}


def load():
    rows = list(csv.reader(open(ROOT / "data/m_MTBLS700_Fec_GC_MS_v2_maf.tsv"), delimiter="\t"))
    runs = {r["sample"]: r for r in csv.DictReader(open(ROOT / "data/gcms_run_times.tsv"), delimiter="\t")}
    h = rows[0]; k = h.index("metabolite_identification")
    idx = [i for i, s in enumerate(h) if s in runs]
    X = np.array([[float(r[i]) for i in idx] for r in rows[1:]])
    return X, [r[k] for r in rows[1:]], [runs[h[i]] for i in idx]


def logfill(X):
    """log10 values; undetected entries get half the compound's smallest detected value."""
    det = X >= FLOOR
    lo = np.where(det, X, np.inf).min(1, keepdims=True) / 2
    return np.log10(np.where(det, X, lo)), det


def zscore(L):
    sd = L.std(1, keepdims=True); sd[sd == 0] = 1
    return (L - L.mean(1, keepdims=True)) / sd


def tree(M):
    d = pdist(M)
    return optimal_leaf_ordering(linkage(d, "ward"), d)


def views(L, det, names, runs):
    """Every view the pages offer: (key, compound rows, sample columns, z-scores).

    Both pages cluster with tree() on these, so cluster numbers agree between them.
    Also returns the kept compounds and each sample's overall signal level.
    """
    common = np.array([a >= .5 and not ARTEFACT.search(n) for a, n in zip(det.mean(1), names)])
    odor = np.array([n in ODOR for n in names])
    level = np.median(L[common], 0)
    group = np.array([r["group"] for r in runs])
    out = []
    for norm, M in (("raw", L), ("centred", L - level)):
        for sk in ("all", "control", "patient"):
            for ck, cm in (("common", common), ("odor", odor)):
                r, c = np.flatnonzero(cm), np.flatnonzero((group == sk) | (sk == "all"))
                out.append((f"{norm}|{sk}|{ck}", r, c, zscore(M[np.ix_(r, c)])))
    return out, np.flatnonzero(common | odor), level
