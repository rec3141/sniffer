"""Let a unitig belong to any number of related strains, judged by its depth across samples.
Usage: refine.py GRAPH_DIR BINS_DIR OUT_DIR [cost=2] [alpha=.03] [keep=0] [beta=0] [marg=0] [gate=0] [rounds=6] [sure=6] [new=0]   (mag-research graph and solver outputs; no truth used)
Bins whose unitigs sit on opposite arms of the same bubbles are treated as strains of one species. Strain depths come
from unitigs held by one strain only; each unitig of the group then goes to the subset of strains whose summed depth
explains its read counts best (negative binomial, `cost` log units per strain), but leaves the solver's choice unless
the gain exceeds `keep` log units; depths are re-estimated and repeated.
beta: log units lost for each strain that does not continue into exactly one neighbour at a unitig end (joint paths).
marg=1: hold each strain whose summed posterior over subsets exceeds one half, instead of the single best subset.
rounds: most rounds of re-estimation. sure: strain depths come only from unitigs whose best subset leads by this much.
new: look for strains without a bin, as a set of at least this many kb whose depths no subset of known strains explains
but one shared depth profile does; 0 does not look. echo: cosine to a known strain's depths above which it is that strain.
gate: leave a group as the solver made it when counts simulated from its own depths are put back wrongly more often
than this fraction (by length); 0 never does."""
import sys, os, re, itertools, collections, numpy as np, pandas as pd
opt = dict(cost=2., alpha=.03, keep=0., beta=0., marg=0., gate=0., rounds=6., sure=6., new=0., echo=.99); opt.update((k, float(v)) for k, v in (a.split("=") for a in sys.argv[4:]))
g, b, out = sys.argv[1:4]; cost, alpha, keep, beta, marg, gate = (opt[k] for k in ("cost", "alpha", "keep", "beta", "marg", "gate")); MAXK = 16; rng = np.random.default_rng(1)
P = pd.read_csv(f"{g}/unitig_prof.tsv", sep="\t"); ids = {u: i for i, u in enumerate(P.unitig_id)}; X = P.len.to_numpy(float)
cols = [c for c in P if re.match(r"touch_reads_s\d+$", c)]; Y = P[cols].to_numpy(float); n = len(P)
seq = [""] * n; nb = collections.defaultdict(set); ends = set()
for l in open(f"{g}/unitig_graph.gfa"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "S" and f[1] in ids: seq[ids[f[1]]] = f[2]
    elif f[0] == "L" and f[1] in ids and f[3] in ids: i, j = ids[f[1]], ids[f[3]]; nb[i].add(j); nb[j].add(i); p, q = 2 * i + (f[2] == "+"), 2 * j + (f[4] == "-"); ends |= {(p, q), (q, p)}
bins = []; B = {}
for l in open(f"{b}/contigs.paths.tsv"):
    c, p = l.rstrip("\n").split("\t")[:2]; k = c.split("_c")[0]
    if k not in B: B[k] = len(bins); bins.append(k)
mem = np.zeros((n, len(bins)), bool)
for l in open(f"{b}/contigs.paths.tsv"):
    c, p = l.rstrip("\n").split("\t")[:2]
    for x in p.split(","): mem[ids["u" + re.match(r"u?(\d+)", x)[1]], B[c.split("_c")[0]]] = True
old = mem.copy(); size = X @ mem
# Strains of one species: at least 20 bubbles with an arm private to each, and 50 per Mb; related species share fewer.
pair = collections.Counter(); one = np.where(mem.sum(1) == 1, mem.argmax(1), -1)
for l in itertools.islice(open(f"{g}/bubbles.tsv"), 1, None):
    a = {one[ids[u]] for u in l.split("\t")[4].split(";") if u in ids} - {-1}; pair.update(itertools.combinations(sorted(a), 2))
dens = {k: c / (min(size[k[0]], size[k[1]]) / 1e6) for k, c in pair.items()}; print("bubbles per Mb of the smaller bin:", {(bins[i][6:], bins[j][6:]): round(dens[i, j]) for (i, j), c in pair.items() if c >= 20})
lab = list(range(len(bins)))
for (i, j), c in pair.items():
    if c >= 20 and dens[i, j] >= 50 and min(size[i], size[j]) > 2e5: a, d = lab[i], lab[j]; lab = [a if x == d else x for x in lab]
groups = [[i for i in range(len(bins)) if lab[i] == x] for x in dict.fromkeys(lab)]; big = [len(G) for G in groups if len(G) > MAXK]; print("groups too large to refine:", big) if big else None; groups = [G for G in groups if 1 < len(G) <= MAXK]
print("strain groups:", [[bins[i] for i in G] for G in groups])
def curve(lam):
    ok = mem.any(1) & (lam > 5); d = pd.DataFrame(dict(x=X[ok], r=Y[ok].sum(1) / lam[ok])); r = d.groupby(pd.qcut(d.x, 25, duplicates="drop"), observed=True).median().drop_duplicates("x")
    t = r.x.max(); return np.where(X > t, r.r.iloc[-1] + (X - t) / 150, np.interp(X, r.x, r.r))
def depths(E):
    D = np.zeros((len(bins), Y.shape[1])); one = (mem.sum(1) == 1) & (E > 1)
    for i in range(len(bins)):
        v = np.flatnonzero(mem[:, i] & one); u = v[firm[v]]
        if not len(u): u = v
        if len(u): R = Y[u] / E[u, None]; w = E[u]; o = np.argsort(R, 0); D[i] = [R[o[:, s], s][np.searchsorted(np.cumsum(w[o[:, s]]), w.sum() / 2)] for s in range(Y.shape[1])]
    return D
def ll(y, mu): mu = np.maximum(mu, .02); r = 1 / alpha; return (y * np.log(mu / (mu + r)) + r * np.log(r / (mu + r))).sum(-1)
ends = np.array(sorted(ends)).reshape(-1, 2); has = np.bincount(ends[:, 0], minlength=2 * n) > 0
def links(m):
    """Broken continuations added by giving each strain to each unitig, with every other unitig held fixed."""
    m = m.astype(float); N = np.zeros((2 * n, m.shape[1])); np.add.at(N, ends[:, 0], m[ends[:, 1] // 2])
    own = np.abs(N - 1) * has[:, None]; p, q = ends.T; o = N[q] - m[p // 2]; d = m[q // 2] * (np.abs(o) - np.abs(o - 1))
    W = own[0::2] + own[1::2]; np.add.at(W, p // 2, -d); return W
def choose(L, S):
    if not marg: return S[L.argmax(1)]
    p = np.exp(L - L.max(1, keepdims=True)); p /= p.sum(1, keepdims=True); m = p @ S > .5; z = ~m.any(1); m[z] = S[L[z].argmax(1)]; return m
Nu, Nv = ends[:, 0] // 2, ends[:, 1] // 2; linked = np.bincount(Nu, minlength=n) > 0
def within(x):
    """Unitigs with graph neighbours, all of them in the set x."""
    return linked & (np.bincount(Nu[~x[Nv]], minlength=n) == 0)
def only(G):
    """Unitigs held by strains of G and by no other."""
    k = mem[:, G].sum(1); return (k > 0) & (k == held)
E = np.maximum(X - 90, 20) / 150; shut = set(); firm = np.ones(n, bool)
def dev(y, mu): return 2 * (ll(y, np.maximum(y, .02)) - ll(y, mu))
def subsets(G): return [c for k in range(1, len(G) + 1) for c in itertools.combinations(G, k)] if len(G) <= 6 else [c for k in (1, 2, 3) for c in itertools.combinations(G, k)] + [tuple(G)]
if opt["new"]:
    # Arms of one bubble belong to one species, so an arm outside the group can still be a missing strain's.
    arms = [(k, ids[x]) for k, l in enumerate(itertools.islice(open(f"{g}/bubbles.tsv"), 1, None)) for x in l.split("\t")[4].split(";") if x in ids]; arms = np.array(arms, int).reshape(-1, 2); nbub = arms[:, 0].max(initial=0) + 1
    D = depths(E); E = curve((mem @ D).sum(1)); D = depths(E); ns = Y.shape[1]; lim = ns + 3 * (2 * ns) ** .5; fresh = []
    for G in groups + [[i] for i in range(len(bins)) if size[i] > 5e5 and not any(i in G for G in groups)]:
        skip = np.zeros(n, bool)
        for _ in range(6):
            held = mem.sum(1); near = mem[:, G].any(1); part = within(near); part[arms[np.bincount(arms[near[arms[:, 1]], 0], minlength=nbub)[arms[:, 0]] > 0, 1]] = True; pool = only(G) | part & (held == 0)
            u = np.flatnonzero(pool & ~skip & (E > 1.5) & (Y.sum(1) >= 10)); best = np.min([dev(Y[u], D[list(c)].sum(0) * E[u][:, None]) for c in subsets(G)], 0); bad = u[best > lim]
            if not len(bad): break
            R = Y[bad] / E[bad][:, None]; seeds = np.argsort(-E[bad])[:300]; fits = np.array([dev(Y[bad], R[i] * E[bad][:, None]) < lim for i in seeds]); kb = fits @ X[bad] / 1e3; h = fits[kb.argmax()]
            for _ in range(5): d = Y[bad[h]].sum(0) / E[bad[h]].sum(); h = dev(Y[bad], d * E[bad][:, None]) < lim
            got = X[bad[h]].sum() / 1e3; print(f"group {[bins[i][6:] for i in G]}: {X[bad].sum() / 1e3:.0f} kb unexplained, best shared profile covers {got:.0f} kb, depths {np.round(d, 1)}")
            # A profile proportional to a known strain's is that strain again (miscounted or repeated pieces), not a new one.
            echo = max(d @ D[c] / (np.linalg.norm(d) * np.linalg.norm(D[c]) + 1e-9) for c in G) > opt["echo"]
            if echo: print("  proportional to a known strain, ignored"); skip[bad[h]] = True; continue
            if got < opt["new"]: break
            k = len(bins); bins.append(f"ns1new{k:03d}"); mem = np.c_[mem, np.zeros(n, bool)]; old = np.c_[old, np.zeros(n, bool)]; mem[bad[h]] = False; mem[bad[h], k] = True; G.append(k); D = depths(E)
        if len(G) > 1 and G not in groups: fresh.append(G)
    groups += fresh; size = X @ mem
for it in range(int(opt['rounds'])):
    D = depths(E); E = curve((mem @ D).sum(1)); D = depths(E); ch = 0
    for gi, G in enumerate(groups):
        if gi in shut: continue
        held = mem.sum(1); u = np.flatnonzero(only(G))
        # Unassigned pieces join when all their graph neighbours already belong to the group.
        u = np.r_[u, np.flatnonzero((held == 0) & within(mem[:, G].any(1)))]
        subs = subsets(G)
        S = np.zeros((len(subs), len(bins)), bool)
        for i, c in enumerate(subs): S[i, list(c)] = True
        mus = np.stack([D[list(c)].sum(0) for c in subs]); like = lambda y: np.stack([ll(y, m * E[u][:, None]) - cost * len(c) for m, c in zip(mus, subs)], 1)
        if it == 0:
            mu = np.maximum((mem[u] @ D) * E[u][:, None], .02); r = 1 / alpha; t = mem[u]; k = t.any(1)
            sim = choose(like(rng.negative_binomial(r, r / (r + mu))), S); err = np.average((sim != t).any(1)[k], weights=X[u][k]); short = X[u] < 400
            es = np.average((sim != t).any(1)[k & short], weights=X[u][k & short]); fit = np.median((like(Y[u]).max(1) - like(rng.negative_binomial(r, r / (r + mu))).max(1))[k])
            print(f"group {[bins[i][6:] for i in G]}: simulated counts misplaced {err:.1%} by length, {es:.1%} under 400 bp; real minus simulated fit {fit:.1f}")
            if gate and err > gate: shut.add(gi); print("  left as the solver made it"); continue
        L = like(Y[u]); key = {tuple(sorted(c)): i for i, c in enumerate(subs)}; cur = np.array([key.get(tuple(np.flatnonzero(old[x])), -1) for x in u]); L[np.arange(len(u))[cur >= 0], cur[cur >= 0]] += keep
        if opt['sure']: top = np.sort(L, 1); firm[u] = top[:, -1] - top[:, -2] > opt['sure']
        m0 = mem[u].copy(); mem[u] = choose(L, S)
        # Joint paths: random halves are updated in turn, so neighbours never swap past each other.
        for _ in range(30 if beta else 0):
            h = rng.random(len(u)) < .5; mem[u[h]] = choose(L[h] - beta * (links(mem)[u[h]] @ S.T), S)
        ch += (m0 != mem[u]).any(1).sum()
    print(f"round {it + 1}: {ch} unitigs changed")
    if ch < 20: break
import shutil
for d, m in (("before", old), ("after", mem)):
    shutil.rmtree(f"{out}/{d}", ignore_errors=True)
    os.makedirs(f"{out}/{d}", exist_ok=True)
    for i, k in enumerate(bins):
        with open(f"{out}/{d}/{k}.fa", "w") as f: f.writelines(f">{P.unitig_id[u]}\n{seq[u]}\n" for u in np.flatnonzero(m[:, i]))
