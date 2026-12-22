"""Kumar et al. 2023 -> same layout as the Reed file. Only loading and cell-type names differ.
Donors P97 P99 P101 P105 P106 P108 P110 P111 P112 (TEST_PLAN.md); donor i (string order, as for Reed) uses seed i for the caps."""
import h5py, anndata as ad, pandas as pd, numpy as np
src='meta/kumar_all.h5ad'; CAP={'luminal':2500,'reference':1000,'other':400}
t=pd.read_pickle('meta/samples.pkl')
q=t[t.proc.astype(str).str.startswith('Reduction')&(t.chem=='v3.1')&(t.geo_time=='3hr_digestion')&(t.luminal>=1200)&(t.reference>=500)]
q=q.sort_values('luminal',ascending=False).groupby('donor',observed=True).head(1); S=dict(zip(q.donor.astype(str),q.index.astype(str)))
assert set(S)=={'P108','P106','P111','P99','P101','P97','P112','P105','P110'},S
D=sorted(S); print('order',D)
f=h5py.File(src); o=ad.io.read_elem(f['obs']); o['row']=np.arange(len(o)); o=o[o.sample_id.astype(str).isin(S.values())].copy()
b=o.broad_cell_type.astype(str); o['group']=b.map(lambda x:'luminal' if x in('lumhr','lumsec') else 'other' if x=='basal' else 'reference')
ct=o.cell_type.astype(str); o['cell_type']=np.where(o.group=='luminal','luminal '+b,np.where(o.group=='other','basal cell',ct))
rows=np.sort(np.concatenate([g.sample(n=min(CAP[n],len(g)),random_state=i).row.values for i,d in enumerate(D) for n,g in o[o.donor_id.astype(str)==d].groupby('group')]))
ob=o.set_index('row',drop=False).loc[rows,['donor_id','sample_id','group','assay','cell_type','author_cell_type','broad_cell_type','tissue','sex','procedure_group','suspension_dissociation_time','n_count_rna']]
names=o.index[o.row.searchsorted(rows)]; ob.index=names; ob.index.name=None
for c in ob: 
    if str(ob[c].dtype)=='category': ob[c]=ob[c].astype(str)
v=ad.io.read_elem(f['raw/var']).copy(); v['feature_id']=v.index; v.index=v.feature_name.astype(str).values
a=ad.AnnData(ad.io.sparse_dataset(f['raw/X'])[rows].astype('float32'),obs=ob,var=v[['feature_id','feature_name']]); a.var_names_make_unique()
a.uns['source']='Kumar et al. 2023, CELLxGENE version 296226b4-4916-44a3-97cc-60bdfb95f2e1; 10x v3.1, 3 h digestion'
import sys; sys.path.insert(0,'/home/claude/rq1-benchmark'); from rq1.data import classify_cells
r=classify_cells(a.obs.cell_type); bad=a.obs[r.values!=a.obs.group.values].cell_type.value_counts(); print('role mismatch',bad.to_dict())
tot=np.asarray(a.X.sum(1)).ravel(); print('integer',np.allclose(a.X.data,np.round(a.X.data)),'totals match labels',np.abs(tot-a.obs.n_count_rna).max())
print(pd.crosstab(a.obs.donor_id,a.obs.group,margins=True)); print(a.obs[a.obs.group=='reference'].broad_cell_type.value_counts(normalize=True).round(3).to_dict())
l=a.obs.group=='luminal'; print('luminal reads median',np.median(tot[l]),'<3000',(tot[l]<3000).mean()); print(pd.Series(tot[l],index=a.obs.donor_id[l]).groupby(level=0).median().to_dict())
a.write_h5ad('kumar2023_selected.h5ad',compression='gzip'); print(a.shape)
