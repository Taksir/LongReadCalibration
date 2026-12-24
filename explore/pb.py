import pickle,re,numpy as np,pandas as pd
W=pd.read_csv('/tmp/x/expr_used3.tsv',sep='\t',index_col=0).fillna(0); R=pd.read_csv('/tmp/x/runs.tsv',sep='\t').drop_duplicates()
sq=lambda a,b:float(((a-b)**2).sum())
def pool(line,prot,meth,rep=None):
    s=R[(R.cellLine.str.lower()==line.lower())&(R.protocol==prot)&(R.method==meth)].runname
    return W[[f'{x}|{meth}' for x in s if rep is None or re.search(rf'[Rr]ep(licate)?{rep}\D',x)]].sum(axis=1)
for t,line,rep in ((3,'MCF7',3),(5,'K562',4)):
    G=[g for g in pickle.load(open(f'/tmp/work/exp/prep_{t}.pkl','rb'))['genes'] if not g['is_spike']]
    S={'salmon':pool(line,'Illumina','salmon_sr',rep),'rsem':pool(line,'Illumina','rsem_sr',rep),'dRNA':pool(line,'directRNA','NanoCount_lr'),'dRNAbam':pool(line,'directRNA','bambu_lr')}
    for pm in ('bambu_lr','NanoCount_lr','salmon_lr'):
        P=pool(line,'PacBio-SMRTcell',pm); print(line,pm,'PacBio total',int(P.sum()),'scale: max gene',end=' ')
        rows=[]
        for g in G:
            p=P.reindex(g['tids']).fillna(0).values; o={k:v.reindex(g['tids']).fillna(0).values for k,v in S.items()}
            if p.sum()<=0 or min(x.sum() for x in o.values())<=0: continue
            pu=p/p.sum(); us={k:x/x.sum() for k,x in o.items()}; us['ours']=g['theta_short']; us['ONTdc']=g['theta_truth']
            rows.append([p.sum(),(1-(pu**2).sum())/p.sum(),g['T'],*[sq(us[k],pu) for k in ('ours','salmon','rsem','ONTdc','dRNA','dRNAbam')],sq(us['ours'],us['ONTdc'])])
        D=pd.DataFrame(rows,columns=['n','noise','T','ours','salmon','rsem','ONTdc','dRNA','dRNAbam','ours_vs_ONT']); print(round(D.n.max()),'median',round(D.n.median(),1))
        for lo in (0,20,50,100):
            d=D[D.n>=lo]; print(f'  n>={lo}: genes {len(d)} noise {d.noise.mean():.3f} ',' '.join(f'{c} {d[c].mean():.3f}' for c in D.columns[3:]))
