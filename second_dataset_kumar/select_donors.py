"""Donor choice by TEST_PLAN.md, from labels only (no expression read, no caller run)."""
import pandas as pd, json, re, numpy as np
o=pd.read_pickle('meta/obs.pkl'); G={}
for s in json.load(open('meta/s.json')):
    m=re.search(r'hbca_c\d+',s['title'])
    if m: a=next(x for x in s['ch'] if x.startswith('assay')); G[m[0]]=('v3.1' if '3.1' in a else 'v2' if 'V2' in a else 'v3', s['title'].split(',')[-1].replace('digstion','digestion'), next(x for x in s['ch'] if 'participant' in x).split(': ')[1])
o['b']=o.broad_cell_type.astype(str); o['g']=o.b.map(lambda x:'luminal' if x in('lumhr','lumsec') else 'other' if x=='basal' else 'reference')
t=o.groupby('sample_id',observed=True).agg(donor=('donor_id','first'),proc=('procedure_group','first'),np_=('procedure_group','nunique'),dis=('reported_diseases','first'),time=('suspension_dissociation_time','first'),loc=('tissue_location','first'),assay=('assay','first'))
c=o.pivot_table(index='sample_id',columns='g',values='n_count_rna',aggfunc='size',observed=True); t=t.join(c)
t['med_lum_reads']=o[o.g=='luminal'].groupby('sample_id',observed=True).n_count_rna.median()
t['chem']=[G.get(i,('?',)*3)[0] for i in t.index]; t['geo_time']=[G.get(i,('?',)*3)[1] for i in t.index]; t['geo_donor']=[G.get(i,('?',)*3)[2] for i in t.index]
print('samples',len(t),'not in GEO',(t.chem=='?').sum(),'donor mismatch',(t.donor.astype(str)!=t.geo_donor).sum(),'nproc>1',(t.np_>1).sum())
print(pd.crosstab([t.proc,t.dis],t.chem)); print(pd.crosstab(t.time,t.geo_time))
t.to_pickle('meta/samples.pkl')
r=t[t.proc.astype(str).str.startswith('Reduction')]; print('reduction: donors by chem',r.groupby('chem').donor.nunique().to_dict())
for ch in('v3','v3.1'):
    q=r[(r.chem==ch)&(r.luminal>=1200)&(r.reference>=500)]
    print('==',ch,'qualifying women',q.donor.nunique()); print(q.groupby('geo_time').donor.nunique()); print(q.groupby('time',observed=True).donor.nunique())
    print(q.sort_values('luminal',ascending=False)[['donor','dis','loc','time','geo_time','luminal','reference','other','med_lum_reads']].to_string())
