"""Are the sample clusters real, and do they track group, run date or detection count?"""
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from prep import *
X,N,R=load(); L,det=logfill(X); f=det.mean(1)
common=np.array([a>=.5 and not ARTEFACT.search(n) for a,n in zip(f,N)]); od=np.array([n in ODOR for n in N])
G=np.array([r["group"] for r in R]); day=np.array([int(r["acquired"][8:10]) for r in R])
print("compounds",len(N),"common non-artefact",common.sum(),"odorants",od.sum(),"placeholder share %.3f"%(1-det.mean()))
def sil(D,c):
    s=[]
    for i in range(len(c)):
        same=c==c[i]; same[i]=False
        if not same.any(): s.append(0); continue
        a=D[i][same].mean(); b=min(D[i][c==u].mean() for u in set(c) if u!=c[i]); s.append((b-a)/max(a,b))
    return np.mean(s)
def ari(a,b):
    from collections import Counter
    from math import comb
    n=len(a); ij=sum(comb(v,2) for v in Counter(zip(a,b)).values()); A=sum(comb(v,2) for v in Counter(a).values()); B=sum(comb(v,2) for v in Counter(b).values()); e=A*B/comb(n,2)
    return (ij-e)/((A+B)/2-e)
rng=np.random.default_rng(1)
for sn,sm in (("all",G!=""),("controls",G=="control"),("patients",G=="patient")):
  for pn,pm in (("common",common),("odorants",od)):
    Z=zscore(L[np.ix_(pm,sm)]).T; D=squareform(pdist(Z)); T=linkage(pdist(Z),"ward")
    u,s,vt=np.linalg.svd(Z-Z.mean(0),full_matrices=False); nd=det[np.ix_(pm,sm)].sum(0); ml=np.median(L[np.ix_(pm,sm)],0)
    print(f"\n{sn}/{pn} n={sm.sum()} p={pm.sum()} PC var {np.round(s[:4]**2/sum(s**2),2)} PC1 r: detected {np.corrcoef(u[:,0],nd)[0,1]:.2f} median level {np.corrcoef(u[:,0],ml)[0,1]:.2f} day {np.corrcoef(u[:,0],day[sm])[0,1]:.2f}; PC2 day {np.corrcoef(u[:,1],day[sm])[0,1]:.2f}")
    for k in (2,3,4,5,6):
        c=fcluster(T,k,"maxclust"); nul=[]; st=[]
        for _ in range(15):
            P=np.array([rng.permutation(z) for z in Z.T]).T; nul.append(sil(squareform(pdist(P)),fcluster(linkage(pdist(P),"ward"),k,"maxclust")))
            q=rng.choice(Z.shape[1],int(Z.shape[1]*.8),replace=False); st.append(ari(c,fcluster(linkage(pdist(Z[:,q]),"ward"),k,"maxclust")))
        print(f"  k={k} sizes {np.bincount(c)[1:]} silhouette {sil(D,c):.3f} (shuffled {np.mean(nul):.3f}) stability ARI {np.mean(st):.2f} | % control {[round(100*np.mean(G[sm][c==j]=='control')) for j in range(1,k+1)]} median day {[int(np.median(day[sm][c==j])) for j in range(1,k+1)]}")
