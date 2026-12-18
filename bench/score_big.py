"""Strain scores for communities of thousands of genomes, from a fixed 1-in-SCALE sample of 31-mers.
Usage: score_big.py GENOMES.txt DEPTHS.tsv OUT.tsv NAME=BIN_DIR ...
GENOMES.txt: strain<TAB>species<TAB>fasta path, one line per replicon. DEPTHS.tsv: strain, then depth per sample (header line).
Strains under MIN_DEPTH pooled or under MIN_KB long (viruses, stray plasmids) are left out of the averages; their k-mers still count against purity.
Columns follow score_bins.py: one bin per strain, best F1 first; sister = share of a bin's strain-private k-mers owned by
other strains of that species. Averages are split by strains with and without a scored sister strain."""
import sys, os, gzip, glob, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
K, SCALE = 31, int(os.environ.get("SCALE", 50)); MIN_DEPTH = float(os.environ.get("MIN_DEPTH", 5)); MIN_KB = float(os.environ.get("MIN_KB", 200)); CPUS = int(os.environ.get("SLURM_CPUS_PER_TASK", 16))
CODE = np.full(256, 4, np.uint8); CODE[list(b"ACGTacgt")] = [0, 1, 2, 3] * 2
def sketch(path):
    """Sorted distinct hashes of the sampled canonical 31-mers of a FASTA file."""
    f = gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb"); parts = []
    for r in f.read().split(b">")[1:]: parts += [r.partition(b"\n")[2].replace(b"\n", b"").replace(b"\r", b""), b"N"]
    c = CODE[np.frombuffer(b"".join(parts), np.uint8)]; out = []
    for s in range(0, max(len(c) - K + 1, 0), 1 << 24):
        x = c[s:s + (1 << 24) + K - 1]; m = len(x) - K + 1
        if m < 1: break
        bad = np.r_[0, np.cumsum(x > 3)]; ok = bad[K:] == bad[:-K]; x = (x & 3).astype(np.uint64); fw = np.zeros(m, np.uint64); rc = np.zeros(m, np.uint64)
        for i in range(K): fw = fw << np.uint64(2) | x[i:i + m]; rc |= (np.uint64(3) - x[i:i + m]) << np.uint64(2 * i)
        h = np.minimum(fw, rc)[ok]; h ^= h >> np.uint64(31); h *= np.uint64(0x9E3779B97F4A7C15); h ^= h >> np.uint64(29); h *= np.uint64(0xBF58476D1CE4E5B9); h ^= h >> np.uint64(32)
        out.append(np.unique(h[h < np.uint64(2**64 // SCALE)]))
    return np.unique(np.concatenate(out)) if out else np.zeros(0, np.uint64)
if __name__ == "__main__":
    G = pd.read_csv(sys.argv[1], sep="\t", header=None, names=["strain", "species", "path"]); dep = pd.read_csv(sys.argv[2], sep="\t", index_col=0).sum(axis=1)
    pool = ProcessPoolExecutor(CPUS); sk = list(pool.map(sketch, G.path, chunksize=4)); strains = list(dict.fromkeys(G.strain)); at = {s: i for i, s in enumerate(strains)}
    sp = G.drop_duplicates("strain").set_index("strain").species.reindex(strains).to_numpy(); n = len(strains); own = [[] for _ in strains]
    for s, k in zip(G.strain, sk): own[at[s]].append(k)
    own = [np.unique(np.concatenate(x)) for x in own]; H = np.concatenate(own); S = np.repeat(np.arange(n), [len(x) for x in own]); o = np.argsort(H, kind="stable"); H, S = H[o], S[o]
    U, st, cnt = np.unique(H, return_index=True, return_counts=True); size = np.array([len(x) for x in own]); owner = np.where(cnt == 1, S[st], -1); tot = np.bincount(owner[owner >= 0], minlength=n)
    real = dep.reindex(strains).fillna(0).to_numpy() >= MIN_DEPTH; real &= size * SCALE / 1e3 >= MIN_KB; many = pd.Series(real).groupby(sp).transform("sum").to_numpy() > 1; print(f"{n} strains, {real.sum()} scored (pooled depth >={MIN_DEPTH:g}, >={MIN_KB:g} kb), {(real & many).sum()} of them with a scored sister strain")
    table = pd.DataFrame(dict(strain=strains, species=sp, depth=dep.reindex(strains).to_numpy(), private_kb=tot * SCALE / 1e3))
    for arg in sys.argv[4:]:
        name, d = arg.split("=", 1); files = sorted(f for e in ("fa", "fna", "fasta", "fa.gz") for f in glob.glob(f"{d}/*.{e}")); I = np.zeros((len(files), n)); O = np.zeros((len(files), n)); N = np.zeros(len(files))
        for b, k in enumerate(pool.map(sketch, files, chunksize=4)):
            N[b] = len(k); i = np.searchsorted(U, k); i[i == len(U)] = 0; h = i[U[i] == k]
            if not len(h): continue
            e = np.repeat(st[h], cnt[h]) + np.arange(cnt[h].sum()) - np.repeat(np.cumsum(cnt[h]) - cnt[h], cnt[h]); I[b] = np.bincount(S[e], minlength=n); w = owner[h]; O[b] = np.bincount(w[w >= 0], minlength=n)
        comp, pure = I / np.maximum(size, 1), I / np.maximum(N, 1)[:, None]; F = 2 * comp * pure / np.maximum(comp + pure, 1e-9); left = np.where(real, F, 0); res = np.zeros((n, 5))
        while left.size and left.max() > .05:
            b, g = np.unravel_index(left.argmax(), left.shape); sis = O[b, sp == sp[g]].sum(); res[g] = 100 * np.array([F[b, g], comp[b, g], pure[b, g], O[b, g] / max(tot[g], 1), 1 - O[b, g] / max(sis, 1)]); left[b] = left[:, g] = 0
        for j, c in enumerate(("F1", "comp", "pure", "own", "sister")): table[f"{name}.{c}"] = res[:, j].round(1)
        print(f"{name}: {len(files)} bins | " + " | ".join(f"{l} ({m.sum()}): F1 {res[m, 0].mean():.1f}, F1>=90 {(res[m, 0] >= 90).sum()}, F1>=50 {(res[m, 0] >= 50).sum()}" for l, m in (("all", real), ("with sister strains", real & many), ("alone", real & ~many)) if m.any()), flush=True)
    table[real].to_csv(sys.argv[3], sep="\t", index=False)
