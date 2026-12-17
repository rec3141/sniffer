#!/usr/bin/env python3
"""Build docs/index.html: an interactive clustered heatmap of the stool volatiles.

Every combination of sample set, compound set and normalisation gets its own
Ward trees (samples and compounds), computed here; z-scores are recomputed in
the page from the embedded log10 values with the same formula as prep.zscore.
"""
import json
import numpy as np
from prep import ROOT, ODOR, load, logfill, tree, views


def main():
    X, names, runs = load()
    L, det = logfill(X)
    vs, keep, level = views(L, det, names, runs)
    trees = {}
    for key, r, c, Z in vs:
        pack = lambda T: [[int(a), int(b), round(float(h), 2)] for a, b, h, _ in T]
        trees[key] = {"rows": np.searchsorted(keep, r).tolist(), "cols": c.tolist(),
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
    print(out, out.stat().st_size, "bytes;", len(keep), "compounds")


if __name__ == "__main__":
    main()
