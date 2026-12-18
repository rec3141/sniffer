"""Score genome bins strain by strain. Usage: score_bins.py NAME=DIR ... (DIR holds one .fa per bin).
Each genome gets at most one bin, best F1 first, on distinct 31-mers:
 comp    % of the genome in its bin      pure   % of the bin found in that genome
 own     % of the genome's private 31-mers (what separates it from its sister strains) in its bin
 sister  % of the bin's private 31-mers that belong to another strain of the same species"""
import glob, sys, numpy as np
from score import U, gs, st, en, owner, names, sp, tot, kmers, load
M = np.zeros(len(U), np.uint32)
for g in range(len(names)): M[np.repeat(np.arange(len(U)), en - st)[gs == g]] |= np.uint32(1 << g)
size = np.array([((M >> g) & 1).sum() for g in range(len(names))])
def stats(files):
    I, Own, N = [], [], []
    for f in files:
        k = np.unique(np.concatenate([kmers(s.encode())[0] for s in load(f)] or [np.zeros(0, np.uint64)]))
        i = np.searchsorted(U, k); i[i == len(U)] = 0; h = i[U[i] == k]
        I.append([((M[h] >> g) & 1).sum() for g in range(len(names))]); o = owner[h]; Own.append(np.bincount(o[o >= 0], minlength=len(names))); N.append(len(k))
    return np.array(I, float), np.array(Own, float), np.array(N, float)
def score(label, d):
    files = sorted(f for e in ("fa", "fna", "fasta") for f in glob.glob(f"{d}/*.{e}")); I, Own, N = stats(files)
    comp, pure = I / size, I / np.maximum(N, 1)[:, None]; F = 2 * comp * pure / np.maximum(comp + pure, 1e-9); left = F.copy(); pick = {}
    while left.size and left.max() > 0.05:
        b, g = np.unravel_index(left.argmax(), left.shape); pick[g] = b; left[b] = left[:, g] = 0
    print(f"\n{label}: {len(files)} bins, {N.sum()/1e6:.1f} M distinct 31-mers; mean strain F1 {100*np.mean([F[pick[g], g] if g in pick else 0 for g in range(len(names))]):.1f}")
    for g, n in enumerate(names):
        if g not in pick: print(f"  {n:13s} no bin"); continue
        b = pick[g]; sis = [x for x in range(len(names)) if sp[x] == sp[g]]
        print(f"  {n:13s} comp {100*comp[b,g]:5.1f}  pure {100*pure[b,g]:5.1f}  own {100*Own[b,g]/tot[g]:5.1f}  sister {100*(1-Own[b,g]/max(Own[b,sis].sum(),1)):5.1f}  F1 {100*F[b,g]:5.1f}  {files[b].split('/')[-1]}")
if __name__ == "__main__":
    for x in sys.argv[1:]: score(*x.split("=", 1))
