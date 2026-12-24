# exploratory: loss curves for long-only, tempered and full joint against three truths (ours, direct-RNA NanoCount, direct-RNA bambu)
import sys,pickle,time,re,numpy as np,pandas as pd
sys.path[:0]=['src','.']
from multiprocessing import Pool
from voilr.estimate import estimate_gene
NG=[0,1,2,4,8,16,32,64,256]; EST=['long','long_u','t3','t10','t30','full']; D=2
def longem(B,z,a,it=200):
    k=z>0; X=B[k]; c=z[k]; T=B.shape[1]; th=np.full(T,1/T)
    for _ in range(it):
        t=th*(X.T@(c/np.maximum(X@th,1e-300)))+a; t/=t.sum()
        if abs(t-th).max()<1e-6: return t
        th=t
    return th
def f(i):
    g=G[i]; rng=np.random.default_rng([11,i]); z=g['z_test'].astype(np.int64); N=int(z.sum()); T=len(g['theta_short'])
    out=np.full((3,len(EST),len(NG)),np.nan)
    TR=[g['theta_truth'],*(r[i] for r in RNA)]
    for jn,n in enumerate(NG):
        ds=[rng.multivariate_hypergeometric(z,min(n,N)).astype(float) for _ in range(D if 0<n<N else 1)] if n else [np.zeros(len(z))]
        for ie,e in enumerate(EST):
            a=.05; y=g['y']*0.
            if e=='long_u': a=1./T   # total pseudo-count 1
            elif e=='full': y=g['y']
            elif e[0]=='t': y=g['y']*min(1.,int(e[1:])/g['nS'])
            v=[]
            for zz in ds:
                if n==0 and e.startswith('long'): th=g['theta_short']
                elif e.startswith('long'): th=longem(g['B'],zz,a)
                else: th=estimate_gene(g['A'],g['eff'],g['B'],y,zz,a,g['theta_short'],300,1e-6)[0]
                v.append([((th-t)**2).sum() if t is not None else np.nan for t in TR])
            out[:,ie,jn]=np.mean(v,0)
    return out
if __name__=='__main__':
    print(__import__('inspect').getsource(estimate_gene)[:1800]) if len(sys.argv)>2 else None
    ti=int(sys.argv[1]); line={1:'Hct116',3:'MCF7',5:'K562'}[ti]
    G=pickle.load(open(f'/tmp/work/exp/prep_{ti}.pkl','rb'))['genes']
    W=pd.read_csv('/tmp/x/expr_used3.tsv',sep='\t',index_col=0).fillna(0); R=pd.read_csv('/tmp/x/runs.tsv',sep='\t').drop_duplicates()
    RNA=[]
    for m in ('NanoCount_lr','bambu_lr'):
        s=R[(R.cellLine.str.lower()==line.lower())&(R.protocol=='directRNA')&(R.method==m)].runname; v=W[[f'{x}|{m}' for x in s]].sum(axis=1)
        r=[]
        for g in G:
            x=v.reindex(g['tids']).fillna(0).values; r.append(x/x.sum() if x.sum()>0 and not g['is_spike'] else None)
        RNA.append(r)
    t=time.time()
    with Pool(4) as p: r=np.array(p.map(f,range(len(G)),chunksize=10))
    pickle.dump(dict(L=r,NG=NG,EST=EST),open(f'/tmp/x/c2_{ti}.pkl','wb'))
    print(line,len(G),'secs',round(time.time()-t,1))
    for k,nm in enumerate(('our direct-cDNA truth','direct-RNA NanoCount','direct-RNA bambu')):
        print(nm); print('   n   ',*['%7d'%n for n in NG])
        for ie,e in enumerate(EST): print('  %-6s'%e,*['%7.4f'%v for v in np.nanmean(r[:,k,ie],0)])
