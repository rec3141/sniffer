"""Where do two strains differ? Variants and shared k-mers inside genes versus between them.
Usage: intergenic.py REF.fna QUERY.fna"""
import sys, re, subprocess, numpy as np
ref, qry = sys.argv[1:3]
seq = {}
for l in open(ref):
    if l[0] == ">": n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip().upper())
seq = {k: "".join(v) for k, v in seq.items()}
cls = {n: np.zeros(len(s), np.int8) for n, s in seq.items()}  # 0 intergenic, 1/2/3 codon position
gff = subprocess.run(["prodigal", "-i", ref, "-f", "gff", "-q"], capture_output=True, text=True).stdout
for l in gff.splitlines():
    f = l.split("\t")
    if len(f) > 6 and f[2] == "CDS":
        a, b = int(f[3]) - 1, int(f[4]); x = np.arange(b - a) % 3 + 1; cls[f[0]][a:b] = x if f[6] == "+" else x[::-1]
cov = {n: np.zeros(len(s), bool) for n, s in seq.items()}; snp = {n: np.zeros(len(s), bool) for n, s in seq.items()}; ind = {n: np.zeros(len(s), bool) for n, s in seq.items()}
for l in subprocess.run(["/data/scratch/envs/parity-tools/bin/minimap2", "-cx", "asm5", "--cs", "--secondary=no", "-t8", ref, qry], capture_output=True, text=True).stdout.splitlines():
    f = l.split("\t")
    if int(f[10]) < 5000: continue
    n, p = f[5], int(f[7]); cov[n][p:int(f[8])] = True
    for op, v in re.findall(r"([:*+\-])([0-9a-z]+)", next(x for x in f if x.startswith("cs:Z:"))[5:]):
        if op == ":": p += int(v)
        elif op == "*": snp[n][p] = True; p += 1
        elif op == "+": ind[n][min(p, len(ind[n]) - 1)] = True
        else: ind[n][p] = True; p += len(v)
C, V, S, I = (np.concatenate([d[n] for n in seq]) for d in (cls, cov, snp, ind)); ig = C == 0
d = lambda m, x: 1000 * x[m & V].sum() / max((m & V).sum(), 1)
print(f"{ref[:-4]} vs {qry[:-4]}: aligned {V.mean():.2f}; intergenic {ig.mean():.2f} of genome")
print(f"  SNPs/kb  intergenic {d(ig,S):.1f} | codon 1 {d(C==1,S):.1f}, 2 {d(C==2,S):.1f}, 3 {d(C==3,S):.1f}, all coding {d(C>0,S):.1f}   indels/kb intergenic {d(ig,I):.2f} coding {d(C>0,I):.2f}")
any_ = np.r_[0, np.cumsum(S | I)]; cb = np.r_[0, np.cumsum(~V)]
for k in (21, 55, 127):
    i = np.arange(len(C) - k); mid = i + k // 2; ok = cb[i + k] == cb[i]; sh = any_[i + k] == any_[i]
    print(f"  k={k}: share of k-mers identical in both strains: centred between genes {sh[ok & ig[mid]].mean():.2f}, in genes {sh[ok & ~ig[mid]].mean():.2f}", end=";")
    # A bubble is a maximal stretch of non-shared k-mers; assign it to where its variants are.
    v = np.flatnonzero((S | I) & V); br = np.flatnonzero(np.diff(v) >= k); st = np.r_[0, br + 1]; en = np.r_[br, len(v) - 1]
    igb = np.array([ig[v[a:b + 1]].mean() for a, b in zip(st, en)]); big = np.array([v[b] - v[a] for a, b in zip(st, en)])
    print(f" {len(st)} bubbles, {np.mean(igb > .5):.2f} mostly between genes, span median {np.median(big):.0f} bp, 90th pct {np.percentile(big, 90):.0f}")
