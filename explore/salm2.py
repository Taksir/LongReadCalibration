import pickle,re,sys,numpy as np,pandas as pd
sys.path[:0]=['src','.']
from voilr.estimate import estimate_gene
import inspect
W=pd.read_csv('/tmp/x/expr_used3.tsv',sep='\t',index_col=0).fillna(0)
R=pd.read_csv('/tmp/x/runs.tsv',sep='\t').drop_duplicates()
sq=lambda a,b:float(((a-b)**2).sum())
def pool(line,prot,meth,rep=None):
    s=R[(R.cellLine.str.lower()==line.lower())&(R.protocol==prot)&(R.method==meth)].runname
    cs=[f'{x}|{meth}' for x in s if rep is None or re.search(rf'[Rr]ep(licate)?{rep}\D',x)]
    return (W[cs].sum(axis=1),len(cs)) if cs else (None,0)
out={}
for t,line,rep in ((1,'Hct116',4),(3,'MCF7',3),(5,'K562',4)):
    G=[g for g in pickle.load(open(f'/tmp/work/exp/prep_{t}.pkl','rb'))['genes'] if not g['is_spike']]
    S={};info={}
    for nm,(p,m,r) in {'salmon_sr':('Illumina','salmon_sr',rep),'rsem_sr':('Illumina','rsem_sr',rep),'dcDNA_bambu':('directcDNA','bambu_lr',None),'dcDNA_nano':('directcDNA','NanoCount_lr',None),'dRNA_salmon':('directRNA','salmon_lr',None),'dRNA_bambu':('directRNA','bambu_lr',None),'dRNA_nano':('directRNA','NanoCount_lr',None),'cDNA_bambu':('cDNA','bambu_lr',None),'PB_bambu':('PacBio-SMRTcell','bambu_lr',None),'PB_salmon':('PacBio-SMRTcell','salmon_lr',None)}.items():
        v,n=pool(line,p,m,r); info[nm]=n
        if v is not None: S[nm]=v
    US={k:[] for k in ['ours_short','ours_truth',*S]}; nS=[]
    for g in G:
        r={k:v.reindex(g['tids']).fillna(0).values for k,v in S.items()}
        if min(x.sum() for x in r.values())<=0: continue
        for k,x in r.items(): US[k].append(x/x.sum())
        US['ours_short'].append(g['theta_short']); US['ours_truth'].append(g['theta_truth']); nS.append(g['nS'])
    nS=np.array(nS); q=np.argsort(np.argsort(nS))*5//len(nS)
    print(f'\n{line} rep{rep} genes {len(nS)} runs {info}')
    rows=['ours_short','salmon_sr','rsem_sr','ours_truth']; cols=[k for k in US if k not in('ours_short',)]
    M=pd.DataFrame([[np.mean([sq(a,b) for a,b in zip(US[i],US[j])]) for j in cols] for i in rows],rows,cols)
    print(M.round(3).to_string())
    print('by depth fifth (median nS',[int(np.median(nS[q==k])) for k in range(5)],')')
    for s in rows[:3]:
        for tr in ('ours_truth','dRNA_bambu','dRNA_nano'):
            e=np.array([sq(a,b) for a,b in zip(US[s],US[tr])]); print(f'  {s:10s} vs {tr:10s}',[round(e[q==k].mean(),3) for k in range(5)])
    out[t]=US
