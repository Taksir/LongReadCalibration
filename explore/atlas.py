# exploratory: usage and short-read bias learned in the other two lines, applied to the third
import sys,pickle,re,numpy as np,pandas as pd
P={t:{g['gid']:g for g in pickle.load(open(f'/tmp/work/exp/prep_{t}.pkl','rb'))['genes'] if not g['is_spike']} for t in (1,3,5)}
line={1:'Hct116',3:'MCF7',5:'K562'}
W=pd.read_csv('/tmp/x/expr_used3.tsv',sep='\t',index_col=0).fillna(0); R=pd.read_csv('/tmp/x/runs.tsv',sep='\t').drop_duplicates()
def pool(l,p,m):
    s=R[(R.cellLine.str.lower()==l.lower())&(R.protocol==p)&(R.method==m)].runname; return W[[f'{x}|{m}' for x in s]].sum(axis=1)
rna={t:pool(line[t],'directRNA','NanoCount_lr') for t in P}
def em(B,z,m,k,it=100):
    q=z>0; X=B[q]; c=z[q]; th=m.copy()
    for _ in range(it):
        t=th*(X.T@(c/np.maximum(X@th,1e-300)))+k*m; t/=t.sum()
        if abs(t-th).max()<1e-6: return t
        th=t
    return th
sq=lambda a,b:((a-b)**2).sum(); nm=lambda x:x/x.sum(); eps=.01
NG=[0,1,2,4,8,16,32]; rng=np.random.default_rng(3); store={}
for t in P:
    oth=[u for u in P if u!=t]; gs=[g for g in P[t] if any(g in P[u] for u in oth)]
    res={}; res2={}; eg=[]
    for gid in gs:
        g=P[t][gid]; os=[P[u][gid] for u in oth if gid in P[u]]
        if any(o['tids']!=g['tids'] for o in os): continue
        T=len(g['tids']); s=g['theta_short']; at=np.mean([o['theta_truth'] for o in os],0); ash=np.mean([o['theta_short'] for o in os],0)
        x=rna[t].reindex(g['tids']).fillna(0).values
        if x.sum()<=0: continue
        d=nm(x); tr=g['theta_truth']
        pri={'short':s,'atlas':nm(at+1e-3)}
        for gam in (.5,1.): pri[f'cal{gam}']=nm((at+eps)*((s+eps)/(ash+eps))**gam)
        z=g['z_test'].astype(np.int64); N=z.sum()
        for p,m in pri.items():
            m=nm(m+1e-4)
            for k in ((10,) if p=='short' else (10,30)):
                for n in NG:
                    th=em(g['B'],rng.multivariate_hypergeometric(z,min(n,N)).astype(float),m,k) if n else m
                    res.setdefault((p,k,n),[]).append(sq(th,tr)); res2.setdefault((p,k,n),[]).append(sq(th,d))
        res.setdefault('own',[]).append(sq(tr,d))
        eg.append((gid,sq(s,tr),np.mean([sq(o['theta_short'],o['theta_truth']) for o in os]),sq(at,tr),sq(os[0]['theta_truth'],os[-1]['theta_truth']),sq(s,ash)))
    print(f"\n{line[t]} genes {len(eg)}; same-line long-read truth vs direct RNA {np.mean(res['own']):.4f}"); 
    for r,tn in ((res,'ours'),(res2,'dRNA')):
        print(tn,'n=',NG)
        for p,k in (('short',10),('atlas',10),('atlas',30),('cal0.5',10),('cal0.5',30),('cal1.0',10)): print(f'  {p:7s} k={k}',*['%.4f'%np.mean(r[p,k,n]) for n in NG])
    E=pd.DataFrame(eg,columns=['gid','e_short','e_short_other','e_atlas','d_others','d_short']).set_index('gid'); print(E.corr('spearman').round(2).to_string()); store[t]=E
pickle.dump(store,open('/tmp/x/atlas.pkl','wb'))
