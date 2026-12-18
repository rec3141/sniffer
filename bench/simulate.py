"""Simulate 2x150 bp reads from a community with strain mixtures. Writes reads_1.fq, reads_2.fq and community.tsv.
With a number N, writes N samples instead (ms/sNN_{1,2}.fq, depths in ms/depth.tsv): each genome's depth is its
COMM depth times a log-normal factor (sd 1) drawn independently per sample, scaled by 4/N, so the pooled depth is
about four times COMM whatever N is. With a directory after N, reads its community from DIR/community.tsv (genome, species, depth) and writes there.
Usage: simulate.py [N [DIR]]"""
import numpy as np, os, sys
H = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(7)
# genome: (species, depth). Real strains, because real differences are not random: they favour
# silent sites, and indels are ~20x denser between genes (see intergenic.py). ANI within species:
# P. vulgatus 98.7-98.8%, B. fragilis 99.7%, A. rectalis 97.4%, E. coli 96.9%.
COMM = {"pvulg_8482": ("pvulg", 24), "pvulg_CL06": ("pvulg", 24), "pvulg_AF120": ("pvulg", 6),
        "bfrag_9343": ("bfrag", 40), "bfrag_AM115": ("bfrag", 10),
        "arect_33656": ("arect", 38), "arect_AF116": ("arect", 2),
        "ecoli_K12": ("ecoli", 20), "ecoli_CFT073": ("ecoli", 20),
        "btheta_5482": ("btheta", 8), "akker_BAA835": ("akker", 3)}
L, INS, SD = 150, 345, 85
COMP = np.full(256, ord("N"), np.uint8); COMP[list(b"ACGTN")] = list(b"TGCAN")
def read(f):  # ambiguous bases become N
    out = []
    for l in open(f):
        if l[0] == ">": out.append([])
        else: out[-1].append(l.strip().upper())
    return [COMP[COMP[np.frombuffer("".join(x).encode(), np.uint8)]] for x in out]
err = np.linspace(.001, .008, L)  # substitution rate along the read, mean 0.45%
OUT = f"{H}/ms"
if len(sys.argv) > 2:
    OUT = sys.argv[2]; COMM = {l.split()[0]: (l.split()[1], float(l.split()[2])) for l in open(f"{OUT}/community.tsv")}; rng = np.random.default_rng(len(COMM) * 1000 + int(sys.argv[1]))
def write(path, depth):
    f1, f2 = open(path + "_1.fq", "wb"), open(path + "_2.fq", "wb"); recs = []
    for name, d in depth.items():
        for c in read(f"{H}/ref/{name}.fna"):
            m = int(len(c) * d / (2 * L)); cc = np.concatenate([c, c[:2000]])
            s = rng.integers(0, len(c), m); ins = np.clip(rng.normal(INS, SD, m), L, 1500).astype(int)
            idx = np.arange(L); a = cc[s[:, None] + idx]; b = COMP[cc[(s + ins - 1)[:, None] - idx]]
            flip = rng.random(m) < .5; r1 = np.where(flip[:, None], b, a); r2 = np.where(flip[:, None], a, b)
            for r in (r1, r2):
                e = rng.random(r.shape) < err; r[e] = rng.choice(np.frombuffer(b"ACGT", np.uint8), e.sum())
            recs.append((r1, r2))
    R1 = np.concatenate([r[0] for r in recs]); R2 = np.concatenate([r[1] for r in recs]); o = rng.permutation(len(R1))
    q = b"\n+\n" + b"F" * L + b"\n"
    for k, i in enumerate(o):
        h = b"@r%d" % k; f1.write(h + b"/1\n" + R1[i].tobytes() + q); f2.write(h + b"/2\n" + R2[i].tobytes() + q)
    f1.close(); f2.close(); print(path, len(R1), "pairs", len(R1) * 2 * L / 1e6, "Mbp", flush=True)
if len(sys.argv) < 3: open(f"{H}/community.tsv", "w").write("".join(f"{k}\t{v[0]}\t{v[1]}\n" for k, v in COMM.items()))
if len(sys.argv) < 2: write(f"{H}/reads", {k: v[1] for k, v in COMM.items()}); sys.exit()
N = int(sys.argv[1]); os.makedirs(OUT, exist_ok=True); t = open(f"{OUT}/depth.tsv", "w"); print("sample", *COMM, sep="\t", file=t)
# exp(-0.5) makes the factor average 1.
F = np.exp(rng.normal(0, 1, (N, len(COMM))) - .5) * 4 / N
for i in range(N):
    dep = {k: v[1] * f for (k, v), f in zip(COMM.items(), F[i])}
    print(f"s{i + 1:02d}", *(f"{x:.2f}" for x in dep.values()), sep="\t", file=t); write(f"{OUT}/s{i + 1:02d}", dep)
