"""Mixtures and caller runs for LAB_AND_PATIENT_TEST_PLAN.md. Calls are saved, never printed. Resumes."""
import sys,pickle,time,shutil; H='/home/claude/rq1-benchmark'; sys.path.insert(0,H)
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
from pathlib import Path
from rq1.callers import call_mixture
G=Path('/home/claude/regner'); B=G/'run2'; B.mkdir(exist_ok=True); RS='/home/claude/mm/root/envs/r/bin/Rscript'
TOOLS={'infercnvpy':('signal_threshold','infercnvpy_cluster'),'copykat':('copykat',),'scevan':('scevan',)}
D,GID,SYM=pickle.load(open(G/'run2_cells.pkl','rb')); SUP=pickle.load(open(G/'run2_support.pkl','rb'))
LUM=['Luminal_Progenitors','Mature_Luminal']; REF=['B_cells','Macrophage','Mast_cells','Plasmablasts','T_cells','Endothelial','Fibroblasts','Perivascular-like_cells']
CAN={6:'Basal-like_BC',12:'Luminal_BC',13:'Luminal_BC',9:'Luminal_BC'}; P2=9
def jobs():
    j=[]
    for w in(1,2,3,4):
        for i in range(5):
            j+=[('T1',w,i,'tumour',p,30,0) for p in(6,12,13)]+[('T1',w,i,'control',p,30,0) for p in(1,2,3,4) if p!=w]+[('T1',w,i,'none',0,0,2)]
            if i<2: j+=[('T1',w,i,'tumour',p,s,3) for s in(10,50) for p in(6,12,13)]
    for i in range(20):
        j+=[('T2',P2,i,'supported',P2,30,1),('T2',P2,i,'all',P2,30,2),('T2',P2,i,'women',i%4+1,30,2)]+[('T2',P2,i,'supported',P2,s,3) for s in(0,10,50)]
    return pd.DataFrame(j,columns='test host mixture arm person share prio'.split()).sort_values('prio',kind='stable')
def take(p,pool,n,r): X,bc,l,c=D[p]; assert len(pool)>=n,(p,len(pool),n); k=r.choice(pool,n,replace=False); return k
def make(test,h,i,arm,p,s):
    seed=[0,{'T1':1,'T2':2}[test],h,i]; r=np.random.default_rng(seed); part=[]  # (person, indices, role, added)
    L=lambda q,labs:np.flatnonzero(np.isin(D[q][2],labs))
    if test=='T1':
        part=[(h,take(h,L(h,LUM),600,r),'luminal',''),(h,take(h,L(h,REF),300,r),'reference',''),(h,take(h,L(h,['Basal_Epithelial_cells']),100,r),'other','')]; split=r.permutation(300)
        if s:
            n=round(s/(100-s)*1000); pool=L(p,[CAN[p]] if arm=='tumour' else LUM); part.append((p,np.random.default_rng(seed+[p]).permutation(pool)[:n],'luminal',arm)); assert len(part[-1][1])==n
    else:
        n=10*s; m=1000-150-n; rs=take(h,L(h,REF),m,r); split=r.permutation(300); a=np.random.default_rng(seed+[7]); c=np.random.default_rng(seed+[8])
        pool={'supported':np.flatnonzero(np.isin(D[h][1],SUP[h]['barcodes'])),'all':L(h,LUM),'women':L(p,LUM)}[arm]; src=p if arm=='women' else h
        part=[(src,a.choice(pool,150,replace=False),'luminal',''),(h,rs[:300],'reference',''),(h,rs[300:],'other','')]+([(h,c.permutation(L(h,[CAN[h]]))[:n],'luminal','tumour')] if n else [])
    X=sp.vstack([D[q][0][k] for q,k,_,_ in part]).tocsr(); o=pd.concat([pd.DataFrame({'source_cell':[f'P{q}|{b}' for b in D[q][1][k]],'cell_type':D[q][2][k],'role':ro,'added':ad_}) for q,k,ro,ad_ in part],ignore_index=True)
    o['orig_name']=o.source_cell; o['is_fake']=False; o['total_counts']=np.asarray(X.sum(1)).ravel(); o['ref_split']=''; f=np.flatnonzero(o.role=='reference'); o.loc[f,'ref_split']='train'; o.loc[f[split[:90]],'ref_split']='heldout'
    o.index=[f'c{x:06d}' for x in range(len(o))]; assert o.source_cell.is_unique
    return ad.AnnData(X=X,obs=o,var=pd.DataFrame({'gene_symbol':SYM.astype(str)},index=GID.astype(str)))
name=lambda q:f'{q.test}_P{q.host}_{q.mixture:02d}_{q.arm}_P{q.person}_{q.share}.pkl.gz'
if __name__=='__main__':
    J=jobs(); T=sys.argv[1]; rev=len(sys.argv)>2; J.to_csv(B/'jobs.csv',index=False)
    for q in (J[::-1] if rev else J).itertuples():
        out=B/T/name(q); out.parent.mkdir(exist_ok=True)
        if out.exists(): continue
        for k in(1,2):
            try:
                t=time.time(); mix=make(q.test,q.host,q.mixture,q.arm,q.person,q.share); wd=B/'work'/f'{T}{rev}_{out.stem}'; shutil.rmtree(wd,ignore_errors=True)
                c,_=call_mixture(mix,tools=TOOLS[T],workdir=wd,rscript=RS,n_cores=1,seed=0); tmp=out.with_name(f'tmp{int(rev)}_'+out.name); mix.obs.join(c).to_pickle(tmp); tmp.rename(out); shutil.rmtree(wd,ignore_errors=True)
                open(B/f'{T}.log','a').write(f'{time.strftime("%F %T")} {out.stem} cells={mix.n_obs} sec={time.time()-t:.0f}\n'); break
            except Exception as e: open(B/f'{T}.log','a').write(f'{time.strftime("%F %T")} {out.stem} FAILED try {k}: {str(e)[-500:]}\n')
        else: (B/f'STOP_{T}').write_text(str(out)); sys.exit(1)
