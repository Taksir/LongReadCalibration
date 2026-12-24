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
Ltr={}
for tr in (0,1):
    L=Lall[:,tr,Lk['t10']]; tb=tab(L); print(f'truth {["ours","dRNA"][tr]}, tempered estimator, no long reads {1000*L[:,0].mean():.1f}, short-only full weight {1000*Lall[:,tr,Lk["full"],0].mean():.1f}')
    for k in (200,500,n):
      for B in (1000,5000,30000):
        ev=lambda S:1000*EL(tb,lamof(S,B,wtrue)).mean()
        m=rho>=np.quantile(rho,.5); top=lambda s:np.argsort(-s,kind='stable')[:k]
        r={'none':np.arange(n),'learned':capk(vb,k,B)}
        if k<n: r|={'K':top(K),'K+expr':top(np.where(m,K,-np.inf)),'expr':top(rho),'gini':top(gini),'lowdepth':top(-nS),'R0':top(R0),'learned_top':top(b)}
        r['VOI_now']=capk(lambda l:R0-(CC/(1+l[:,None]*MM)).sum(1),k,B); r['VOI_d3']=capk(lambda l:gini*l/(3+l),k,B)
        r['hind']=capk(lambda l:tb[:,0]-EL(tb,l),k,B,wtrue)
        print(f'  k={k} B={B}: '+'  '.join(f'{a} {ev(S):.1f}({len(S)})' for a,S in r.items()))
