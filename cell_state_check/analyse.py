"""Within-mixture effects of cell state on false malignant calls. Exploratory: written after all calls were read.
Effect = call rate of the top quarter minus the bottom quarter (quarters set within each mixture), in percentage points;
LumHR minus LumSec within each mixture. Mixture values are averaged per donor; 95% CI = bootstrap over donors (2,000)."""
import numpy as np,pandas as pd
d=pd.read_pickle('cells.pkl'); d['lumi']=np.log10(d.umi); rng=np.random.default_rng(0)
def boot(v):
    v=np.asarray(v,float); v=v[~np.isnan(v)]; b=v[rng.integers(0,len(v),(2000,len(v)))].mean(1); return v.mean(),*np.percentile(b,[2.5,97.5])
rows=[]
for k,g in d.groupby(['dataset','caller','setting','depth']):
    g=g.copy(); called=g.called.values
    m=g.groupby('mixture').called.transform('mean'); tot=called.var(); share_between=np.var(m)/tot if tot>0 else np.nan
    res=dict(dataset=k[0],caller=k[1],setting=k[2],depth=k[3],rate=100*called.mean(),between_mixture_share=100*share_between if tot>0 else np.nan)
    for v in('lumi','genes','prolif'):
        q=g.groupby('mixture')[v].rank(pct=True); hi=g[q>.75].groupby('mixture').called.mean(); lo=g[q<=.25].groupby('mixture').called.mean()
        per=(100*(hi-lo)).groupby(g.groupby('mixture').donor.first()).mean(); e=boot(per); res.update({f'{v}_Q4-Q1':e[0],f'{v}_lo':e[1],f'{v}_hi':e[2]})
    s=g.groupby(['mixture','subtype']).called.mean().unstack(); per=(100*(s.LumHR-s.LumSec)).groupby(g.groupby('mixture').donor.first()).mean(); e=boot(per)
    res.update({'HR-Sec':e[0],'HR-Sec_lo':e[1],'HR-Sec_hi':e[2]})
    mm=g.groupby('mixture').agg(r=('called','mean'),u=('lumi','mean'),donor=('donor','first')); mm['u']=mm.u-mm.groupby('donor').u.transform('mean'); mm['r']=mm.r-mm.groupby('donor').r.transform('mean')
    res['between_mix_corr_depth']=np.corrcoef(mm.u,mm.r)[0,1] if mm.r.std()>0 else np.nan
    rows.append(res)
r=pd.DataFrame(rows); r.to_csv('cellstate_effects.csv',index=False)
f=lambda a,b,c:f'{a:+.1f} ({b:+.1f} to {c:+.1f})'
r['UMI']=[f(*x) for x in r[['lumi_Q4-Q1','lumi_lo','lumi_hi']].values]; r['genes']=[f(*x) for x in r[['genes_Q4-Q1','genes_lo','genes_hi']].values]
r['prolif']=[f(*x) for x in r[['prolif_Q4-Q1','prolif_lo','prolif_hi']].values]; r['LumHR-LumSec']=[f(*x) for x in r[['HR-Sec','HR-Sec_lo','HR-Sec_hi']].values]
pd.set_option('display.width',300,'display.max_colwidth',30)
print(r[['dataset','caller','setting','depth','rate','between_mixture_share','UMI','genes','prolif','LumHR-LumSec','between_mix_corr_depth']].round(1).to_string(index=False))
print('corr log UMI vs genes', d.groupby('dataset')[['lumi','genes']].corr().round(2))
