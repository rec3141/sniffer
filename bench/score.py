"""Score assemblies against the strain community without aligning. Usage: score.py NAME=FILE ...
(FASTA or GFA). COMMUNITY names another community.tsv. Works on 31-mers private to one genome:
 kept      % of each genome's private 31-mers present anywhere in the assembly
 kept>=1kb the same, counting only pieces of at least 1 kb
 error     31-mers found in no genome, per 1000 assembly 31-mers
 switch    within a piece, changes from one strain's private sequence to another's, per Mb
 chimera   the same between species; jump: same genome, but distance off by more than 1 kb"""
import numpy as np, os, sys, gzip
H = os.path.dirname(os.path.abspath(__file__)); K = 31
C = np.full(256, 4, np.uint8); C[list(b"ACGT")] = range(4); C[list(b"acgt")] = range(4)
def kmers(s):
    c = C[np.frombuffer(s, np.uint8)]; n = len(c) - K + 1
    if n <= 0: return np.zeros(0, np.uint64), np.zeros(0, int)
    f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64); bad = np.zeros(n, bool)
    for i in range(K):
        x = c[i:i + n].astype(np.uint64); bad |= x > 3; x &= np.uint64(3)
        f = (f << np.uint64(2)) | x; r |= (x ^ np.uint64(3)) << np.uint64(2 * i)
    ok = np.flatnonzero(~bad); return np.minimum(f, r)[ok], ok
def load(p):
    o = gzip.open(p, "rt") if p.endswith(".gz") else open(p); out, cur = [], []
    for l in o:
        if l.startswith("S\t"): out.append(l.split("\t", 3)[2].strip())
        elif l[0] == ">": out.append("".join(cur)); cur = []
        elif not p.replace(".gz", "").endswith("gfa"): cur.append(l.strip())
    out.append("".join(cur)); return [s for s in out if len(s) >= K]
comm = [l.split() for l in open(os.environ.get("COMMUNITY", f"{H}/community.tsv"))]; names = [c[0] for c in comm]; sp = [c[1] for c in comm]
ks, gs, ps, glen = [], [], [], []
for g, n in enumerate(names):
    off = 0
    for s in load(f"{H}/ref/{n}.fna"):
        k, p = kmers(s.encode()); ks.append(k); gs.append(np.full(len(k), g, np.int16)); ps.append(p + off); off += len(s) + 10**8
        if len(glen) == g: glen.append(len(s))
ks, gs, ps = map(np.concatenate, (ks, gs, ps)); o = np.argsort(ks, kind="stable"); ks, gs, ps = ks[o], gs[o], ps[o]
first = np.r_[True, ks[1:] != ks[:-1]]; U = ks[first]; st = np.flatnonzero(first); en = np.r_[st[1:], len(ks)]
one = en - st == 1; same = np.minimum.reduceat(gs, st) == np.maximum.reduceat(gs, st)
owner = np.where(same, gs[st], -1); pos = np.where(one, ps[st], -1)
tot = np.bincount(owner[owner >= 0], minlength=len(names))
def score(label, path):
    segs = load(path); got, got1 = np.zeros(len(U), bool), np.zeros(len(U), bool)
    total = bad = sw = ch = jump = 0; bp = sum(map(len, segs)); lens = np.array(sorted(map(len, segs))[::-1])
    segs.sort(key=len, reverse=True); B = []
    # N-joined batches keep numpy fast on millions of short pieces
    for s in segs:
        for piece in ([s] if len(s) >= 1000 else []):
            k, p = kmers(piece.encode()); i = np.searchsorted(U, k); i[i == len(U)] = 0; hit = U[i] == k
            total += len(k); bad += (~hit).sum(); got[i[hit]] = got1[i[hit]] = True
            a = hit & (owner[i] >= 0); ow, pp, q = owner[i][a], pos[i][a], p[a]
            if len(ow) < 2: continue
            # An owner counts only if it holds for 5 private 31-mers in a row, so a lone error base does not.
            c = np.flatnonzero(np.r_[True, ow[1:] != ow[:-1]]); run = np.diff(np.r_[c, len(ow)]); lab = ow[c][run >= 5]
            for x, y in zip(lab, lab[1:]):
                if x != y: sw += sp[x] == sp[y]; ch += sp[x] != sp[y]
            m = (ow[1:] == ow[:-1]) & (pp[1:] >= 0) & (pp[:-1] >= 0)
            dr, da = np.abs(pp[1:] - pp[:-1])[m], (q[1:] - q[:-1])[m]; gl = np.array(glen)[ow[1:][m]]
            jump += (np.minimum(np.abs(dr - da), np.abs(gl - dr - da)) > 1000).sum()
        if len(s) < 1000: B.append(s)
    for j in range(0, len(B), 200000):
        k, _ = kmers("N".join(B[j:j + 200000]).encode()); i = np.searchsorted(U, k); i[i == len(U)] = 0; hit = U[i] == k
        total += len(k); bad += (~hit).sum(); got[i[hit]] = True
    big = lens[lens >= 1000]; n50 = big[np.searchsorted(np.cumsum(big), big.sum() / 2)] if len(big) else 0
    r = lambda g: np.bincount(owner[g & (owner >= 0)], minlength=len(names)) / tot * 100; a, b = r(got), r(got1); mb = big.sum() / 1e6
    print(f"\n{label}: {bp/1e6:.1f} Mb, >=1kb {mb:.1f} Mb N50 {n50}, error {1000*bad/max(total,1):.1f}/1000, switch {sw/mb:.1f}/Mb, chimera {ch}, jump {jump}")
    print("  kept      " + "  ".join(f"{n} {x:.0f}" for n, x in zip(names, a))); print("  kept>=1kb " + "  ".join(f"{n} {x:.0f}" for n, x in zip(names, b)))
if __name__ == "__main__":
    print("private 31-mers", dict(zip(names, tot.tolist())))
    for x in sys.argv[1:]: score(*x.split("=", 1))
