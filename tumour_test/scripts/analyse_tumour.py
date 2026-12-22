"""Analysis for TUMOUR_TEST_PLAN.md. Written before any call was read. Usage: analyse_tumour.py <run folder> <out folder>"""
import sys,json; from pathlib import Path; import numpy as np,pandas as pd
B,O=Path(sys.argv[1]),Path(sys.argv[2]); O.mkdir(parents=True,exist_ok=True); jobs=pd.read_csv(B/'jobs.csv')
T={'copykat':'copykat','scevan':'scevan','signal_threshold':'infercnvpy','infercnvpy_cluster':'infercnvpy'}
rows=[]
for q in jobs.itertuples():
    f=f'{q.donor}_{q.mixture:03d}_{q.arm}_P{q.person}_{q.share}.pkl.gz'
    for t,d in T.items():
        c=pd.read_pickle(B/d/f); lum=c[(c.role=='luminal')&(~c.is_fake.astype(bool))&(c.added=='')][t]; add=c[c.added!=''][t]; h=c[c.ref_split=='heldout'][t]
        p=lambda s:100*s.mean() if s.notna().any() else np.nan
        rows.append(dict(dataset=q.dataset,donor=q.donor,mixture=q.mixture,arm=q.arm,person=q.person,share=q.share,tool=t,n_luminal=len(lum),luminal_called=p(lum),luminal_not_scored=100*lum.isna().mean(),
            n_added=len(add),added_called=p(add) if len(add) else np.nan,added_not_scored=100*add.isna().mean() if len(add) else np.nan,heldout_called=p(h)))
r=pd.DataFrame(rows); r.to_csv(O/'per_mixture.csv',index=False); assert len(r)==374*4
def ci(v,seed=0):
    v=np.asarray(v,float); rng=np.random.default_rng(seed); b=v[rng.integers(0,len(v),(5000,len(v)))].mean(1); return v.mean(),*np.percentile(b,[2.5,97.5])
out=[];ver={}
for t in T:
    x=r[r.tool==t]
    for s in(30,10,50):
        tu=x[(x.arm=='tumour')&(x.share==s)]; co=x[(x.arm=='control')&(x.share==s)]; a=tu.groupby('donor').luminal_called.mean(); b=co.groupby('donor').luminal_called.mean().loc[a.index]; ds=tu.groupby('donor').dataset.first()
        assert len(a)==17
        for name,k in(('all',ds.index),('Reed',ds.index[ds=='Reed']),('Kumar',ds.index[ds=='Kumar'])):
            R,C,F=ci(a[k]),ci(b[k]),ci((b-a)[k]); det=tu[tu.donor.isin(k)].groupby('donor').added_called.mean(); D=ci(det); G=ci(det-a[k])
            out.append(dict(tool=t,share=s,women=name,**{f'{n}{e}':v for n,z in(('tumour_rate',R),('control_rate',C),('fall',F),('tumour_cells_found',D),('gap_found_minus_false',G)) for e,v in zip(('','_lo','_hi'),z)}))
            if s==30 and name=='all':
                per={int(p):ci(g.groupby('donor').luminal_called.mean()) for p,g in tu.groupby('person')}
                fixed=all(v[2]<=5 for v in per.values()); v='FIXED' if fixed else 'PARTLY FIXED' if F[1]>10 else 'NOT FIXED' if R[1]>5 and F[2]<10 else 'UNCLEAR'
                fd={int(p):ci(g.groupby('donor').added_called.mean()) for p,g in tu.groupby('person')}
                ver[t]=dict(verdict=v,informative=bool(D[0]>=50),decides=t in('copykat','scevan'),per_tumour_false_rate=per,per_tumour_found=fd)
        if s==30:
            z=[o for o in out if o['tool']==t and o['share']==30]; ver[t]['datasets_opposite']=bool(z[1]['fall']*z[2]['fall']<0)
m=pd.DataFrame(out); m.to_csv(O/'summary.csv',index=False); (O/'verdict.json').write_text(json.dumps(ver,indent=1))
n=r[r.arm=='none'].groupby(['tool','donor']).luminal_called.mean().groupby('tool').apply(lambda v:pd.Series(ci(v),index=['rate','lo','hi'])).unstack(); n.to_csv(O/'no_addition.csv')
pd.set_option('display.width',260,'display.max_columns',40); print(m.round(1).to_string()); print(n.round(1)); print(json.dumps(ver,indent=1,default=float))
print(r.groupby(['tool','arm','share'])[['luminal_not_scored','added_not_scored','heldout_called','added_called']].mean().round(1))
