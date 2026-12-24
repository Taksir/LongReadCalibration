import sys,pickle,numpy as np
sys.path[:0]=['src','.']
from scipy.stats import poisson
from voilr.design import gene_design
from voilr import policies as P
ti=int(sys.argv[1]); c=pickle.load(open(f'/tmp/x/c2_{ti}.pkl','rb')); G=pickle.load(open(f'/tmp/work/exp/prep_{ti}.pkl','rb'))['genes']; NG=np.array(c['NG']); EST=c['EST']
keep=[i for i,g in enumerate(G) if not g['is_spike'] and np.isfinite(c['L'][i]).all()]; G=[G[i] for i in keep]; Lall=c['L'][keep]; n=len(G)
wtrue=np.array([g['z_test'].sum() for g in G],float); wtrue/=wtrue.sum()
rho=np.array([g['nS']/(g['eff']@g['theta_short']) for g in G]); rho/=rho.sum()
K=np.array([g['K'] for g in G]); K=np.where(np.isfinite(K),K,-np.inf); nS=np.array([g['nS'] for g in G])
gini=np.array([1-(g['theta_short']**2).sum() for g in G]); T=np.array([g['T'] for g in G])
r=[gene_design(g['A'],g['eff'],g['B'],g['theta_short'],g['nS'],.05) for g in G]; R0=np.array([x['R0'] for x in r]); CC,MM=P.pack_curves([x['c'] for x in r],[x['m'] for x in r])
lamg=np.concatenate([[0],np.geomspace(.01,3000,120)]); ns=np.unique(np.concatenate([np.arange(0,41),np.geomspace(41,4000,60).astype(int)]))
full=np.arange(0,6000); pos=np.minimum(np.searchsorted(ns,full),len(ns)-1); PW=np.zeros((len(lamg),len(ns)))
for j,l in enumerate(lamg): np.add.at(PW[j],pos,poisson.pmf(full,l))
x=np.log2(1+np.minimum(ns,256)); xp=np.log2(1+NG)
def tab(L): return np.array([np.interp(x,xp,l) for l in L])@PW.T
def EL(tb,lam):
    y=np.interp(np.log(np.maximum(lam,1e-9)+.01),np.log(lamg+.01),np.arange(len(lamg))); i=np.minimum(y.astype(int),len(lamg)-2); f=y-i; q=np.arange(len(lam)); return tb[q,i]*(1-f)+tb[q,i+1]*f
def lamof(S,B,w): 
    l=np.zeros(n); l[S]=B*w[S]/w[S].sum(); return l
def nocap(h,B,w=rho):   # greedy on capacity grid without gene limit; objective uses planner's own value function
    best=(-1,None)
    for C in np.geomspace(np.sort(w)[:20].sum(),w.sum(),80):
        v=h(B/C*w); o=np.argsort(-v/w); cs=np.cumsum(w[o]); S=o[cs<=C]
        if len(S)==0: continue
        z=h(lamof(S,B,w)).sum()
        if z>best[0]: best=(z,S)
    return best[1]
Lk={e:EST.index(e) for e in EST}

from numpy import mean
LN={1:'Hct116',3:'MCF7',5:'K562'}; oth=[u for u in LN if u!=ti]
O=[{g['gid']:g for g in pickle.load(open(f'/tmp/work/exp/prep_{u}.pkl','rb'))['genes'] if not g['is_spike']} for u in oth]
b=np.full(n,np.nan)
for i,g in enumerate(G):
    e=[((o[g['gid']]['theta_short']-o[g['gid']]['theta_truth'])**2).sum() for o in O if g['gid'] in o]
    if e: b[i]=mean(e)
print('test',ti,'genes',n,'with reference',np.isfinite(b).sum()); seen=np.isfinite(b); b=np.where(seen,b,np.nanmean(b))
def capk(h,k,B,w=rho):
    best=(-1,None)
    for C in np.geomspace(np.sort(w)[:20].sum(),w.sum(),100):
        v=h(B/C*w); 
        for o in (np.argsort(-v/w),np.argsort(-v)):
            q=[];W=0
            for g in o[:6*k] if k<n else o:
                if W+w[g]<=C and v[g]>0: q.append(g);W+=w[g]
                if len(q)==k: break
            if not q: continue
            z=h(lamof(np.array(q),B,w)).sum()
            if z>best[0]: best=(z,np.array(q))
    return best[1]
kap=10.
vb=lambda l:b*(1-(kap/(kap+l))**2)-gini*l/(kap+l)**2

import warnings
tids=[g['tids'] for g in G]
# A: design robustness across estimators (panel fixed with kappa 10)
def topk(s_,k): return np.argsort(-s_,kind='stable')[:k]
m=rho>=np.quantile(rho,.5)
for k,B in ((200,1000),(200,5000),(500,5000)):
    pan={'none':np.arange(n),'learned':capk(vb,k,B),'learned_top':topk(b,k),'K':topk(K,k),'K+expr':topk(np.where(m,K,-np.inf),k),'expr':topk(rho,k),'lowdepth':topk(-nS,k),'R0':topk(R0,k),'gini':topk(gini,k),'VOI_now':capk(lambda l:R0-(CC/(1+l[:,None]*MM)).sum(1),k,B),'VOI_d3':capk(lambda l:gini*l/(3+l),k,B)}
    for tr in (0,1):
        for est in ('full','long','t10'):
            L=Lall[:,tr,Lk[est]]; tb=tab(L); s0=L[:,0].mean()
            print(f'k={k} B={B} truth {["ours","dRNA"][tr]} {est:4s} GAIN x1000: '+'  '.join(f'{a} {1000*(s0-EL(tb,lamof(S,B,wtrue)).mean()):.1f}' for a,S in pan.items()))
# B: with the reference usage as prior (kappa 30), which panel helps?
def em(Bm,z,mm,kk,it=60):
    q=z>0; X=Bm[q]; c=z[q]; th=mm.copy()
    for _ in range(it):
        t=th*(X.T@(c/np.maximum(X@th,1e-300)))+kk*mm; t/=t.sum()
        if abs(t-th).max()<1e-5: return t
        th=t
    return th
idx=np.where(seen)[0]; rng=np.random.default_rng(5); NN=[0,1,2,4,8,16,32,64,256]; LA=np.zeros((n,len(NN))); shift=np.zeros(n); vb2=np.zeros(n)
for i in idx:
    g=G[i]; os_=[o[g['gid']] for o in O if g['gid'] in o]; at=np.mean([o['theta_truth'] for o in os_],0)+1e-3; at/=at.sum(); z=g['z_test'].astype(np.int64)
    shift[i]=((g['theta_short']-np.mean([o['theta_short'] for o in os_],0))**2).sum(); vb2[i]=((os_[0]['theta_truth']-os_[-1]['theta_truth'])**2).sum()/2
    for j,nn in enumerate(NN): LA[i,j]=((( em(g['B'],rng.multivariate_hypergeometric(z,min(nn,z.sum())).astype(float),at,30) if nn else at)-g['theta_truth'])**2).sum()
un=np.where(~seen)[0]; tb=tab(LA); u=seen/seen.sum()
def ev(S,B): return 1000*(u*(tb[:,0]-EL(tb,lamof(S,B,wtrue)))).sum()
print(f'reference-prior world: genes {len(idx)}, error without new reads {1000*(u*LA[:,0]).sum():.2f}')
from scipy.stats import spearmanr
print('  spearman with reference-prior error: shift %.2f between-line %.2f gini %.2f K %.2f'%tuple(spearmanr(LA[idx,0],x[idx])[0] for x in (shift,vb2,gini,np.where(np.isfinite(K),K,0))))
nn=lambda x:np.where(seen,x,-1e9)
for k,B in ((200,5000),(500,5000),(500,30000)):
    pr=.5*(shift/shift[idx].mean()+vb2/max(vb2[idx].mean(),1e-9))
    P2={'none':idx,'shift':topk(nn(shift),k),'between':topk(nn(vb2),k),'both':topk(nn(pr),k),'voi_shift':capk(lambda l:np.where(seen,(shift+1e-9)*(1-(30/(30+l))**2),0),k,B),'K':topk(nn(np.where(np.isfinite(K),K,0)),k),'expr':topk(nn(rho),k),'gini':topk(nn(gini),k),'hind':capk(lambda l:np.where(seen,tb[:,0]-EL(tb,l),0),k,B,wtrue)}
    print(f'  k={k} B={B} GAIN x1000: '+'  '.join(f'{a} {ev(S,B):.2f}' for a,S in P2.items()))
