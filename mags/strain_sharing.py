"""How many people carry the same strain? Usage: strain_sharing.py MEGAHIT_DIR OUT_PREFIX
Each contig of at least 20 kb is compared with every other person's whole assembly through a 1-in-200 sample of 31-mers.
Containment C of its k-mers gives identity C^(1/31): same strain at >=99.9% (C >= 0.97), same species at >=95% (C >= 0.20).
Containment is a floor: assembly gaps in the other person lower it. Contigs are weighted by length."""
import sys, os, glob, gzip, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); K, SCALE, MINLEN = 31, 200, 20000
CODE = np.full(256, 4, np.uint8); CODE[list(b"ACGTacgt")] = [0, 1, 2, 3] * 2; LIM = np.uint64(2**64 // SCALE)
def sample(f):
    L, buf = [], []
    for r in gzip.open(f, "rb").read().split(b">")[1:]: s = r.partition(b"\n")[2].replace(b"\n", b""); L.append(len(s)); buf += [s, b"N"]
    x = CODE[np.frombuffer(b"".join(buf), np.uint8)]; L = np.array(L); H, C = [], []; ends = np.cumsum(L + 1)
    for a in range(0, len(x) - K + 1, 1 << 24):
        y = x[a:a + (1 << 24) + K - 1]; m = len(y) - K + 1; bad = np.r_[0, np.cumsum(y > 3)]; ok = bad[K:] == bad[:-K]; y = (y & 3).astype(np.uint64); fw = np.zeros(m, np.uint64); rc = np.zeros(m, np.uint64)
        for i in range(K): fw = fw << np.uint64(2) | y[i:i + m]; rc |= (np.uint64(3) - y[i:i + m]) << np.uint64(2 * i)
        h = np.minimum(fw, rc); h ^= h >> np.uint64(31); h *= np.uint64(0x9E3779B97F4A7C15); h ^= h >> np.uint64(29); h *= np.uint64(0xBF58476D1CE4E5B9); h ^= h >> np.uint64(32)
        p = np.flatnonzero(ok & (h < LIM)); H.append(h[p]); C.append(np.searchsorted(ends, p + a, side="right"))
    H, C = np.concatenate(H), np.concatenate(C); big = L[C] >= MINLEN; return np.unique(H), H[big], C[big], L
if __name__ == "__main__":
    F = sorted(f for f in glob.glob(sys.argv[1] + "/*.fa.gz") if "unitigs" not in f); names = [os.path.basename(f)[:-6] for f in F]; n = len(F)
    with ProcessPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", 8)) // 2) as ex: R = list(ex.map(sample, F))
    U = np.unique(np.concatenate([r[1] for r in R])); P = np.zeros((len(U), n), bool); print(n, "samples;", len(U), "distinct sampled k-mers on long contigs", flush=True)
    for j, r in enumerate(R): i = np.searchsorted(U, r[0]); i[i == len(U)] = 0; P[i[U[i] == r[0]], j] = True
    strain = np.zeros((n, n)); species = np.zeros((n, n)); rows = []
    for j, (_, h, c, L) in enumerate(R):
        o = np.argsort(c, kind="stable"); h, c = h[o], c[o]; ids, st = np.unique(c, return_index=True); M = np.add.reduceat(P[np.searchsorted(U, h)], st, axis=0, dtype=np.int32) / np.diff(np.r_[st, len(c)])[:, None]; M[:, j] = 0
        l = L[ids]; strain[j] = l @ (M >= .97); species[j] = l @ (M >= .2); rows.append(pd.DataFrame(dict(sample=names[j], len=l, strain=(M >= .97).sum(1), species=(M >= .2).sum(1))))
    T = pd.concat(rows); T.to_csv(sys.argv[2] + ".contigs.tsv.gz", sep="\t", index=False); pd.DataFrame(strain / 1e6, names, names).round(3).to_csv(sys.argv[2] + ".strain_mb.tsv", sep="\t"); pd.DataFrame(species / 1e6, names, names).round(2).to_csv(sys.argv[2] + ".species_mb.tsv", sep="\t")
    w = T.len / T.len.sum(); print(f"{len(T)} contigs >=20 kb, {T.len.sum() / 1e9:.1f} Gb")
    for k in ("strain", "species"): print(f"share of long-contig sequence whose {k} is found in at least N other people:", {N: f"{100 * w[T[k] >= N].sum():.0f}%" for N in (1, 2, 4, 9, 19, 49)})
    for t in (1, 2, 5): print(f"others sharing >={t} Mb of same-strain sequence, per person (10/50/90%):", np.percentile(((strain / 1e6) >= t).sum(1), [10, 50, 90]))
    a, b = np.unravel_index(np.argsort(-strain, axis=None)[:15], strain.shape); print("closest pairs (Mb same-strain):", [(names[i], names[k], round(strain[i, k] / 1e6, 1)) for i, k in zip(a, b)])
