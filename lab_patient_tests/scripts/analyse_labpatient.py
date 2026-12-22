"""Rules of LAB_AND_PATIENT_TEST_PLAN.md. Written before any call was read. Usage: <run folder> <out folder>"""
import sys,json; from pathlib import Path; import numpy as np,pandas as pd
B,O=Path(sys.argv[1]),Path(sys.argv[2]); O.mkdir(parents=True,exist_ok=True); J=pd.read_csv(B/'jobs.csv'); T={'copykat':'copykat','scevan':'scevan','signal_threshold':'infercnvpy','infercnvpy_cluster':'infercnvpy'}
rows=[];cells={}
for q in J.itertuples():
    f=f'{q.test}_P{q.host}_{q.mixture:02d}_{q.arm}_P{q.person}_{q.share}.pkl.gz'
    for t,d in T.items():
        c=pd.read_pickle(B/d/f); own=c[(c.role=='luminal')&(c.added=='')]; add=c[c.added!='']; p=lambda s:100*s.mean() if s.notna().any() else np.nan
        rows.append(dict(test=q.test,host=q.host,mixture=q.mixture,arm=q.arm,person=q.person,share=q.share,tool=t,false=p(own[t]),not_scored=100*own[t].isna().mean(),added=p(add[t]),heldout=p(c[c.ref_split=='heldout'][t])))
        if q.test=='T2' and q.share==30: cells.setdefault((t,q.arm),[]).append(own.set_index('source_cell')[t])
r=pd.DataFrame(rows); r.to_csv(O/'per_mixture.csv',index=False); V={}
for t in T:
    x=r[(r.tool==t)&(r.test=='T1')&(r.share==30)]; tu,co=x[x.arm=='tumour'],x[x.arm=='control']; pair=tu.groupby(['host','person']).false.mean(); w=tu.groupby('host').false.mean(); found=tu.groupby('host').added.mean().mean()
    v='NOT INFORMATIVE' if found<50 else 'PASS' if (pair<=5).all() else 'FAIL' if (w>5).sum()>=3 else 'UNCLEAR'
    V[t]={'T1':dict(verdict=v,false=w.mean(),by_woman=w.round(2).to_dict(),pairs={f'W{a}-T{b}':round(z,2) for (a,b),z in pair.items()},control=co.groupby('host').false.mean().mean(),control_by_woman=co.groupby('host').false.mean().round(1).to_dict(),control_added=co.added.mean(),found=found,none=r[(r.tool==t)&(r.test=='T1')&(r.arm=='none')].groupby('host').false.mean().mean(),
        shares={s:r[(r.tool==t)&(r.test=='T1')&(r.arm=='tumour')&(r.share==s)].groupby('person').false.mean().round(1).to_dict() for s in(10,50)})}
    z={}
    for a in('supported','all','women'):
        M=pd.concat(cells[t,a],axis=1); A=M.values; ok=~np.isnan(A); A0=np.nan_to_num(A); rng=np.random.default_rng(0); b=[]
        for _ in range(5000):
            k=np.bincount(rng.integers(0,A.shape[1],A.shape[1]),minlength=A.shape[1]); u=np.bincount(rng.integers(0,A.shape[0],A.shape[0]),minlength=A.shape[0]); b.append(100*(u@A0@k)/(u@ok@k))
        y=r[(r.tool==t)&(r.test=='T2')&(r.arm==a)&(r.share==30)]; z[a]=dict(false=100*A0.sum()/ok.sum(),lo=np.percentile(b,2.5),hi=np.percentile(b,97.5),mix_le5=int((y.false<=5).sum()),min=y.false.min(),max=y.false.max(),found=y.added.mean())
    s=z['supported']; v='NOT INFORMATIVE' if s['found']<50 else 'PASS' if s['hi']<=5 and s['mix_le5']>=18 else 'FAIL' if s['lo']>5 else 'UNCLEAR'
    V[t]['T2']=dict(verdict=v,**z,shares=r[(r.tool==t)&(r.test=='T2')&(r.arm=='supported')].groupby('share')[['false','added']].mean().round(1).to_dict('index'))
(O/'verdict.json').write_text(json.dumps(V,indent=1,default=float)); print(json.dumps(V,indent=1,default=lambda q:round(float(q),2)))
