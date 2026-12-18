"""Tables for the CAMI 3 toy comparison. Run in bench/cami3 (scores.tsv, depths.tsv, genomes.tsv): strain F1 per method,
for single samples restricted to genomes with >=5x in that sample, and by where the sister strains live."""
import pandas as pd, numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
s=pd.read_csv('scores.tsv',sep='\t').set_index('strain'); d=pd.read_csv('depths.tsv',sep='\t',index_col=0).reindex(s.index)
V=[(0,1),(2,7),(3,5),(4,8),(6,19),(9,12),(10,15),(11,13),(14,16),(17,18)]; g=pd.read_csv('genomes.tsv',sep='\t',header=None,names=['strain','species']).drop_duplicates('strain').set_index('strain').species
D=pd.read_csv('depths.tsv',sep='\t',index_col=0); sp=g.reindex(D.index).values
m=[c[:-3] for c in s if c.endswith('.F1')]; print(m)
for name,cols in (('first visits',[str(a) for a,b in V]),('second visits',[str(b) for a,b in V])):
    best=d[cols].max(axis=1); ok=best>=5
    # sister at >=1x in the same sample as the strain's best one
    top=d[cols].idxmax(axis=1); sis=[]
    for x in s.index: w=D.loc[(sp==s.species[x])&(D.index!=x),top[x]]; sis.append(w.max() if len(w) else 0)
    sis=np.array(sis); k=np.where(sis>=1,'sister in the same sample','none in the same sample')
    print(name,'genomes with >=5x in one sample:',ok.sum()); print(s[ok].groupby(k[ok])[[c+'.F1' for c in m]].mean().round(1).T); print(pd.Series(k[ok]).value_counts())
W=pd.DataFrame({i:D[[str(a),str(b)]].sum(axis=1) for i,(a,b) in enumerate(V)}); home=W.reindex(s.index).idxmax(axis=1); rest=[]; cos=[]
for x in s.index:
    o=(sp==s.species[x])&(D.index!=x); w=W.loc[o,home[x]]; rest.append(w.sum()); c=[str(i) for i in V[home[x]]]; a=D.loc[x,c].values
    if len(w) and w.max()>=5: b=D.loc[w.idxmax(),c].values; cos.append(a@b/np.linalg.norm(a)/np.linalg.norm(b))
    else: cos.append(np.nan)
n=s.groupby('species').species.transform('size'); rest=np.array(rest); cos=np.array(cos)
kind=np.where(n==1,'1 no sister',np.where(rest<1,'2 sisters only in other people',np.where(rest<5,'3 weak sister same person',np.where(cos>.999,'5 same person, constant ratio','4 same person, ratio shifts'))))
c=['refine','metabat','person_refine','person_mb2','person_mb20','single_v1','single_v2','single_mb_v1','single_mb_v2']
print(s.groupby(kind)[[x+'.F1' for x in c]].mean().round(1).join(pd.Series(kind).value_counts().rename('n')))
for x in ('person_refine','person_mb2'): print(x, s.groupby(kind)[[x+'.comp',x+'.pure',x+'.sister']].mean().round(1).to_string())
for t in (50,70,90,95): print(t,{x:int((s.loc[n>1,x+'.F1']>=t).sum()) for x in c})
