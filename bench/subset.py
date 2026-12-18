"""Can depth across samples say which strains share a unitig? Uses the true strain depths and memberships.
Usage: subset.py GRAPH_DIR DEPTH.tsv. For every unitig, all subsets of its species' strains compete under a
negative-binomial model of its read counts; the score is how often the true subset wins."""
import sys, itertools, numpy as np, pandas as pd
from score import kmers, U, names, sp; from score_bins import M
g, dep = sys.argv[1:3]
D = pd.read_csv(dep, sep="\t", index_col=0)[names].to_numpy().T                        # genome x sample
P = pd.read_csv(f"{g}/unitig_prof.tsv", sep="\t"); S = D.shape[1]
# touch_reads counts every read overlapping the unitig outside its k-1 overlaps with neighbours, so what it can
# catch per unit of depth depends on length alone; that curve is fitted below from the data.
Y = P[[f"touch_reads_s{i}" for i in range(S)]].to_numpy(float); X = P["len"].to_numpy(float)
seq = {}
for l in open(f"{g}/unitig_graph.gfa"):
    if l[0] == "S": f = l.split("\t", 3); seq[f[1]] = f[2].strip()
truth = np.zeros(len(P), np.uint32)                                                    # genomes holding every 31-mer
for u, n in enumerate(P.unitig_id):
    k, _ = kmers(seq[n].encode()); i = np.searchsorted(U, k); i[i == len(U)] = 0; ok = U[i] == k
    truth[u] = np.bitwise_and.reduce(M[i]) if len(k) and ok.all() else 0
print(f"{len(P)} unitigs, {np.mean(truth > 0):.2f} lie whole in at least one genome")
mem = np.stack([(truth >> i) & 1 for i in range(len(names))], 1).astype(float); lam = (mem @ D).sum(1)
ok = (truth > 0) & (lam > 5); q = pd.qcut(X[ok], 25, duplicates="drop"); r = pd.DataFrame(dict(x=X[ok], r=Y[ok].sum(1) / lam[ok])).groupby(q, observed=True).median()
r = r.drop_duplicates("x"); top = r.x.max(); E = np.where(X > top, r.r.iloc[-1] + (X - top) / 150, np.interp(X, r.x, r.r)); print("reads per unit depth by length", dict(zip(r.x.astype(int), r.r.round(2))))
def ll(y, mu, a): mu = np.maximum(mu, .02); r = 1 / a; return (y * np.log(mu / (mu + r)) + r * np.log(r / (mu + r))).sum(-1)
for a, cost in ((.01, 0), (.01, 3), (.03, 0), (.03, 3), (.03, 6), (.1, 3)):
    rows = []
    for s in dict.fromkeys(sp):
        G = [i for i in range(len(names)) if sp[i] == s]
        if len(G) < 2: continue
        mask = np.uint32(sum(1 << i for i in G)); u = np.flatnonzero((truth & mask == truth) & (truth > 0))
        subs = [c for n in range(1, len(G) + 1) for c in itertools.combinations(G, n)]
        L = np.stack([ll(Y[u], D[list(c)].sum(0) * E[u][:, None], a) - cost * len(c) for c in subs], 1)
        bits = np.array([sum(1 << i for i in c) for c in subs], np.uint32); win = bits[L.argmax(1)]; srt = np.sort(L, 1); gap = srt[:, -1] - srt[:, -2]
        rows.append(pd.DataFrame(dict(sp=s, n=[bin(x).count("1") for x in truth[u]], len=P.len.to_numpy()[u], ok=win == truth[u], gap=gap)))
    R = pd.concat(rows); R["size"] = pd.cut(R.len, [0, 150, 200, 300, 600, 2000, 1e9], labels=["<=150", "<=200", "<=300", "<=600", "<=2k", ">2k"])
    print(f"\nalpha {a} cost {cost}: right subset {R.ok.mean():.3f}, weighted by length {np.average(R.ok, weights=R.len):.3f}; where the gap is >3 ({np.mean(R.gap > 3):.2f} of them) {R.ok[R.gap > 3].mean():.3f}")
    if (a, cost) == (.03, 3): print(R.pivot_table(index="sp", columns="size", values="ok", observed=True).round(2)); print(R.pivot_table(index="sp", columns="n", values="ok").round(2))
