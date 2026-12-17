#!/usr/bin/env python3
"""Build docs/index.html: an interactive clustered heatmap of the stool volatiles.

Every combination of sample set, compound set and normalisation gets its own
Ward trees (samples and compounds), computed here; z-scores are recomputed in
the page from the embedded log10 values with the same formula as prep.zscore.
"""
import json
import numpy as np
from prep import ROOT, ARTEFACT, ODOR, load, logfill, zscore, tree


def main():
    X, names, runs = load()
    L, det = logfill(X)
    common = np.array([a >= .5 and not ARTEFACT.search(n) for a, n in zip(det.mean(1), names)])
    odor = np.array([n in ODOR for n in names])
    keep = np.flatnonzero(common | odor)
    level = np.median(L[common], 0)
    group = np.array([r["group"] for r in runs])
    sets = {"all": group != "", "control": group == "control", "patient": group == "patient"}
    trees = {}
    for norm, M in (("raw", L), ("centred", L - level)):
        for sk, sm in sets.items():
            for ck, cm in (("common", common), ("odor", odor)):
                r, c = np.flatnonzero(cm), np.flatnonzero(sm)
                Z = zscore(M[np.ix_(r, c)])
                pack = lambda T: [[int(a), int(b), round(float(h), 2)] for a, b, h, _ in T]
                trees[f"{norm}|{sk}|{ck}"] = {
                    "rows": [int(np.searchsorted(keep, i)) for i in r], "cols": c.tolist(),
                    "rt": pack(tree(Z)), "ct": pack(tree(Z.T))}
    data = {
        "names": [names[i] for i in keep],
        "odor": [ODOR.get(names[i], "") for i in keep],
        "samples": [[r["sample"], r["group"], r["block"], r["acquired"]] for r in runs],
        "level": np.round(level, 3).tolist(),
        "L": [[round(float(v), 2) for v in L[i]] for i in keep],
        "det": ["".join("1" if v else "0" for v in det[i]) for i in keep],
        "trees": trees}
    page = (ROOT / "scripts/heatmap_template.html").read_text()
    out = ROOT / "docs/index.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(page.replace("/*DATA*/null", json.dumps(data, separators=(",", ":")).replace("</", "<\\/")))
    print(out, out.stat().st_size, "bytes;", common.sum(), "common,", odor.sum(), "odorants")


if __name__ == "__main__":
    main()
