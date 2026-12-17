#!/usr/bin/env python3
"""Measure H2S and methanethiol from the raw ion traces (data/eics.npz).

H2S elutes at ~105 s on top of the air peak, where m/z 34 is mostly 18O16O and
m/z 33 also has an air contribution. Both scale with m/z 32, so their ratios to
32 just before H2S elutes (100.5-103 s) are used to subtract the air.
H2S is confirmed by m/z 33 (HS+), expected at ~0.42 of m/z 34 (H2S+).
Methanethiol (m/z 47) elutes at ~117 s, over a baseline at 112-114 s.
Areas are raw detector counts x seconds, not scaled to the internal standard.
Writes data/h2s_methanethiol.tsv.
"""
import csv
import numpy as np
from prep import ROOT, load


def rho(a, b):
    r = lambda x: np.argsort(np.argsort(x))
    return np.corrcoef(r(a), r(b))[0, 1]


def main():
    d = np.load(ROOT / "data/eics.npz")
    ions, samples = list(d["ions"]), list(d["samples"])
    X, names, runs = load()
    at = {r["sample"]: i for i, r in enumerate(runs)}
    g = np.arange(98, 124, .25)
    win = lambda a, b: (g >= a) & (g < b)
    pre, peak = win(100.5, 103), win(103.5, 109)
    out = []
    for s in samples:
        t = {m: np.interp(g, d[s + "|rt"], d[s + "|eic"][ions.index(m)]) for m in (32, 33, 34, 47)}
        ex = {m: t[m] - t[m][pre].sum() / t[32][pre].sum() * t[32] for m in (33, 34)}
        noise = ex[34][pre].std() * .25 * np.sqrt(peak.sum())
        base = np.median(t[47][win(112, 114)])
        out.append((s, ex[34][peak].sum() * .25, ex[33][peak].sum() * .25, noise,
                    g[peak][ex[34][peak].argmax()], (t[47] - base)[win(115, 122)].sum() * .25))
    a34, a33, noise, apex, mt = np.array([o[1:] for o in out]).T
    found = (a34 > 5 * noise) & (a33 > 0) & (abs(apex - 105) <= 1)
    with open(ROOT / "data/h2s_methanethiol.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow("sample group acquired h2s_mz34_area h2s_mz33_area h2s_noise h2s_apex_s h2s_found methanethiol_mz47_area".split())
        for i, o in enumerate(out):
            r = runs[at[o[0]]]
            w.writerow([o[0], r["group"], r["acquired"], *(f"{v:.0f}" for v in o[1:4]), f"{o[4]:.2f}", int(found[i]), f"{o[5]:.0f}"])
    G = np.array([runs[at[s]]["group"] for s in samples]); T = np.array([runs[at[s]]["acquired"] for s in samples])
    tab = X[names.index("Methanethiol"), [at[s] for s in samples]]
    print(f"H2S found in {found.sum()} of {len(samples)}; area percentiles 5/50/95/100 {np.round(np.percentile(a34, [5, 50, 95, 100]))}; min {a34.min():.0f}")
    print(f"m/z 33 vs 34: median ratio {np.median(a33[found] / a34[found]):.2f}, r {np.corrcoef(a33, a34)[0, 1]:.3f}")
    print(f"Spearman: H2S-methanethiol {rho(a34, mt):.2f}; raw-published methanethiol {rho(mt, tab):.2f}")
    for q in ("control", "patient"):
        m = G == q
        print(f"{q}: found {found[m].sum()}/{m.sum()}, median area {np.median(a34[m]):.0f}, 90th/10th pct {np.divide(*np.percentile(a34[m], [90, 10])):.1f}, H2S vs run time rho {rho(a34[m], T[m]):.2f}, H2S-methanethiol rho {rho(a34[m], mt[m]):.2f}")


if __name__ == "__main__":
    main()
