import sys,pickle,numpy as np
sys.path[:0]=['src','.']
from voilr.estimate import estimate_gene
from scipy.stats import spearmanr
P=[pickle.load(open(f'/tmp/work/exp/prep_{t}.pkl','rb'))['genes'] for t in range(6)]
D=[{g['gid']:g for g in p} for p in P]
sq=lambda a,b:((a-b)**2).sum()
print('cross-line: truth(line A) as the estimate for line B, against short-only error of B')
for A,B in ((1,3),(1,5),(3,1),(3,5),(5,1),(5,3)):
    c=[g for g in D[A] if g in D[B] and not D[A][g]['is_spike']]
    x=np.array([sq(D[A][g]['theta_truth'],D[B][g]['theta_truth']) for g in c]); eB=np.array([sq(D[B][g]['theta_short'],D[B][g]['theta_truth']) for g in c]); eA=np.array([sq(D[A][g]['theta_short'],D[A][g]['theta_truth']) for g in c])
    ss=np.array([sq(D[A][g]['theta_short'],D[B][g]['theta_short']) for g in c])
    print(A,B,len(c),'cross-line truth err %.4f  short err B %.4f  short A vs short B %.4f  spearman(eA,eB) %.3f'%(x.mean(),eB.mean(),ss.mean(),spearmanr(eA,eB)[0]))
print('sequins: error against known')
rows=[]
for t in range(6):
    for g in P[t]:
        if g['theta_known'] is None: continue
        k=g['theta_known']; z=g['z_test']; n=z.sum()
        r=[t,n,g['nS'],sq(g['theta_short'],k),sq(g['theta_truth'],k)]
        for kap in (np.inf,300,100,30,10): r.append(sq(estimate_gene(g['A'],g['eff'],g['B'],g['y']*min(1,kap/g['nS']),z,.05,None,3000,1e-9)[0],k))
        r.append(sq(estimate_gene(g['A'],g['eff'],g['B'],g['y']*min(1,10/g['nS']),None,.05,None,3000,1e-9)[0],k)); r.append(g['T']); rows.append(r)
R=np.array(rows); print('n rows',len(R),'cols: short, truthLR | joint kap inf,300,100,30,10 | short tempered 10')
for t in range(6):
    s=R[:,0]==t; print(t,s.sum(),'med n test',np.median(R[s,1]),'med nS',np.median(R[s,2]),np.round(R[s,3:11].mean(0),4))
print('all',np.round(R[:,3:11].mean(0),4), 'T',np.unique(R[:,11],return_counts=True))
s=R[:,1]>=30; print('n>=30',s.sum(),np.round(R[s,3:11].mean(0),4))
