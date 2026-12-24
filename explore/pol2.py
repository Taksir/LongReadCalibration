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
print('test',ti,'genes',n)
for tr in (0,1):
  for est in ('t10','long','full'):
    L=Lall[:,tr,Lk[est]]; tb=tab(L); s0=L[:,0].mean(); print(f'truth {["ours","dRNA"][tr]} estimator {est}: no long reads {1000*s0:.1f}')
    for B in (1000,3000,10000,30000):
        res={}
        ev=lambda S:1000*EL(tb,lamof(S,B,wtrue)).mean()
        res['none']=(ev(np.arange(n)),n)
        for nm,sc in (('K',K),('expr',rho),('gini',gini),('lowexpr',-rho),('R0',R0)):   # baselines: best panel size chosen with hindsight
            o=np.argsort(-sc,kind='stable'); v=[(ev(o[:k]),k) for k in np.unique(np.geomspace(50,n,30).astype(int))]; res[nm+'*']=min(v)
        S=nocap(lambda l:R0-(CC/(1+l[:,None]*MM)).sum(1),B); res['VOI_now']=(ev(S),len(S))
        for kk in (3,10):
            S=nocap(lambda l:gini*l/(kk+l),B); res[f'VOI_d{kk}']=(ev(S),len(S))
        S=nocap(lambda l:l/(10+l),B); res['breadth']=(ev(S),len(S))
        S=nocap(lambda l:tb[:,0]-EL(tb,l),B,wtrue); res['hind']=(ev(S),len(S))
        print(f'  B={B}: '+'  '.join(f'{a} {v:.1f}({k})' for a,(v,k) in res.items()))
