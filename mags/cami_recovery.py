"""Fate of each scored CAMI 3 genome in the pooled graph run, from a 1-in-50 sample of 31-mers: share of its k-mers in the
graph (nodes, contigs), in kept bins and in unbinned shards; the same for k-mers no other genome has (p. columns); and the
refined bins holding most of those private k-mers. Writes cami3/recovery.tsv. Run by cami_recovery.sbatch."""
import sys,glob,numpy as np,pandas as pd
sys.path.insert(0,'/project/6043541/rec3141/sniffer/ry')
from score_big import sketch
from concurrent.futures import ProcessPoolExecutor
C='/project/6043541/rec3141/sniffer/cami3'
if __name__=='__main__':
    import os
    T=os.environ['SLURM_TMPDIR']; G=pd.read_csv(f'{C}/genomes.tsv',sep='\t',header=None,names=['s','sp','p']); G.p=[f"{T}/g/source_genomes/{os.path.basename(x)}" for x in G.p]
    S=pd.read_csv(f'{C}/scores.tsv',sep='\t')
    P=ProcessPoolExecutor(32); sk=list(P.map(sketch,G.p,chunksize=4)); own={}
    for a,b in zip(G.s,sk): own.setdefault(a,[]).append(b)
    sets={}
    for n in ('nodes','contigs'):
        # Cut the file into pieces at record starts so the k-mer pass runs on all cores.
        x=open(f'{C}/ry/graph/{n}.fa','rb').read(); cut=[0]+[x.index(b'\n>',len(x)*k//128)+1 for k in range(1,128)]+[len(x)]; fs=[]
        for k in range(128):
            f=f'{T}/{n}{k}.fa'; open(f,'wb').write(x[cut[k]:cut[k+1]]); fs.append(f)
        sets['graph:'+n]=np.unique(np.concatenate(list(P.map(sketch,fs)))); print(n,len(sets['graph:'+n]),flush=True)
    for n,d in (('kept','ry/bins/kept_bins'),('shards','ry/bins/unbinned_shards')):
        sets[n]=np.unique(np.concatenate(list(P.map(sketch,[x for x in glob.glob(f'{C}/{d}/*') if x.endswith(('.fa','.fna','.fasta'))],chunksize=4))))
    has=lambda k,u: u[np.minimum(np.searchsorted(u,k),len(u)-1)]==k
    own={a:np.unique(np.concatenate(v)) for a,v in own.items()}; U,c=np.unique(np.concatenate(list(own.values())),return_counts=True); one=U[c==1]
    real=list(S.strain); out=pd.DataFrame({'strain':real,'kb':[len(own[a])*50/1e3 for a in real]}); priv={a:own[a][has(own[a],one)] for a in real}
    for n,u in sets.items(): out[n]=[100*has(own[a],u).mean() for a in real]; out['p.'+n]=[100*has(priv[a],u).mean() if len(priv[a]) else np.nan for a in real]
    bins=[f for f in glob.glob(f'{C}/ry/refined/after/*') if f.endswith(('.fa','.fna','.fasta'))]; bk=list(P.map(sketch,bins,chunksize=4))
    H=np.array([[has(priv[a],k).mean() if len(priv[a]) and len(k) else 0 for k in bk] for a in real]); out['p.best']=100*H.max(1); out['p.second']=100*np.sort(H,1)[:,-2]; out['bestbin']=[os.path.basename(bins[i]) for i in H.argmax(1)]; out['nbins5']=(H>.05).sum(1)
    out.round(1).to_csv(f'{C}/recovery.tsv',sep='\t',index=False); print(out.describe())
