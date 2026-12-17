#!/usr/bin/env python3
"""Build docs/tsne.html: linked t-SNE maps of samples and compounds.

Both maps use the same z-scored log10 matrix (samples by compound profile,
compounds by sample profile). Each is the lowest-KL run of several seeds.
Prints how well each map keeps true neighbours and whether neighbours share
group, run day or signal level.
"""
import json
import numpy as np
from scipy.spatial.distance import cdist
from sklearn.manifold import TSNE, trustworthiness
from prep import ROOT, ARTEFACT, ODOR, load, logfill, zscore

SEEDS = 8


def embed(Z, perplexity):
    fits = [TSNE(perplexity=perplexity, init="random", random_state=s, learning_rate="auto").fit(Z) for s in range(SEEDS)]
    Y = min(fits, key=lambda f: f.kl_divergence_).embedding_
    Y = Y - (Y.max(0) + Y.min(0)) / 2
    return Y / np.abs(Y).max(), trustworthiness(Z, Y, n_neighbors=10)


def neighbours(Z, k=10):
    D = cdist(Z, Z); np.fill_diagonal(D, np.inf)
    return D.argsort(1)[:, :k]


def main():
    X, names, runs = load()
    L, det = logfill(X)
    common = np.array([a >= .5 and not ARTEFACT.search(n) for a, n in zip(det.mean(1), names)])
    keep = np.flatnonzero(common | np.array([n in ODOR for n in names]))
    level = np.median(L[common], 0)
    group = np.array([r["group"] for r in runs])
    day = np.array([int(r["acquired"][8:10]) for r in runs])
    maps = {}
    for norm, M in (("raw", L), ("centred", L - level)):
        for sk in ("all", "control", "patient"):
            c = np.flatnonzero((group == sk) | (sk == "all"))
            Z = zscore(M[np.ix_(keep, c)])
            S, ts = embed(Z.T, min(30, len(c) // 4))
            C, tc = embed(Z, 15)
            nb = neighbours(Z.T)
            same = (group[c][nb] == group[c][:, None]).mean()
            base = sum((group[c] == g).mean() ** 2 for g in set(group[c]))
            dd = np.abs(day[c][nb] - day[c][:, None]).mean()
            d0 = np.abs(day[c][:, None] - day[c]).mean()
            print(f"{norm:8}{sk:8} trust samples {ts:.2f} compounds {tc:.2f} | neighbours same group {same:.2f} (chance {base:.2f}), day gap {dd:.1f} (chance {d0:.1f})")
            maps[f"{norm}|{sk}"] = {"cols": c.tolist(), "S": np.round(S, 3).tolist(), "C": np.round(C, 3).tolist(),
                                    "ts": round(float(ts), 2), "tc": round(float(tc), 2)}
    data = {"names": [names[i] for i in keep], "odor": [ODOR.get(names[i], "") for i in keep],
            "samples": [[r["sample"], r["group"], r["block"], r["acquired"]] for r in runs],
            "level": np.round(level, 3).tolist(), "L": [[round(float(v), 2) for v in L[i]] for i in keep],
            "det": ["".join("1" if v else "0" for v in det[i]) for i in keep], "maps": maps}
    page = (ROOT / "scripts/tsne_template.html").read_text()
    out = ROOT / "docs/tsne.html"
    out.write_text(page.replace("/*DATA*/null", json.dumps(data, separators=(",", ":")).replace("</", "<\\/")))
    print(out, out.stat().st_size, "bytes;", len(keep), "compounds")


if __name__ == "__main__":
    main()
