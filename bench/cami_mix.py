"""How much strain mixture do the CAMI 3 toy samples hold, and can depth across samples separate it?
Usage: cami_mix.py COVERAGE_DIR SAMPLE_SUBJECT.tsv   (species = first two words of the assembly name)"""
import sys, glob, re, numpy as np, pandas as pd, itertools, collections
D = pd.DataFrame({int(re.search(r"_(\d+)\.tsv", f)[1]): pd.read_csv(f, sep="\t", header=None, index_col=0)[1].groupby(level=0).sum() for f in glob.glob(sys.argv[1] + "/*.tsv")}).fillna(0).sort_index(axis=1)
sub = pd.read_csv(sys.argv[2], sep="\t", index_col=0).subject_id; sub = [sub[f"sample_{c}"] for c in D]
# Replicons of one assembly (NAME__ACCESSION) are one genome, at its deepest replicon's depth (the files list no lengths).
D = D.groupby([re.sub(r"^ASV[\d.]+_+", "", x).split("_genomic")[0] for x in D.index]).max()
sp = np.array(["_".join(x.split("_")[:2]) for x in D.index]); V = D.to_numpy(); N = V.shape[1]
print(len(D), "genomes,", len(set(sp)), "species names; genomes per sample", (V > 0).sum(0).min(), "-", (V > 0).sum(0).max(), "; at >=1x", (V >= 1).sum(0).min(), "-", (V >= 1).sum(0).max())
print("pooled depth quantiles 10/25/50/75/90%:", np.percentile(V.sum(1), [10, 25, 50, 75, 90]).round(1)); print("samples holding a genome at >=0.5x:", collections.Counter(np.minimum((V >= .5).sum(1), 10)))
P = V.sum(1) >= 5; c = collections.Counter(sp[P]); print(P.sum(), "genomes with pooled depth >=5x in", len(c), "species;", sum(v for v in c.values() if v > 1), "of them in", sum(v > 1 for v in c.values()), "multi-strain species; strains per species", sorted(collections.Counter(c.values()).items()))
for t in (1, 5): print(f"species with 2+ strains at >={t}x in one sample, per sample:", [sum(v > 1 for v in collections.Counter(sp[V[:, s] >= t]).values()) for s in range(N)])
cos = []; same = []
for s in set(sp):
    for i, j in itertools.combinations(np.flatnonzero((sp == s) & P), 2):
        a, b = V[i], V[j]; cos.append(a @ b / np.linalg.norm(a) / np.linalg.norm(b)); same.append(((a >= 1) & (b >= 1)).sum())
cos, same = np.array(cos), np.array(same); print(len(cos), "strain pairs; ever together at >=1x:", (same > 0).sum(), "; of those depth cosine <0.5 / 0.5-0.9 / 0.9-0.99 / >0.99:", [int(((cos > a) & (cos <= b) & (same > 0)).sum()) for a, b in ((-1, .5), (.5, .9), (.9, .99), (.99, 2))])
a = [(V[i, s], V[i, t]) for i in range(len(V)) for s in range(N) for t in range(s + 1, N) if sub[s] == sub[t] and max(V[i, s], V[i, t]) >= 1]; print("genomes >=1x in a person that are >=0.1x in both visits:", np.mean([min(x) >= .1 for x in a]).round(2))
for s, v in c.most_common(12): print(f"  {s} {v} strains >=5x pooled")
