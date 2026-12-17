"""Rebuild the RQ1 cells by report v3.2, Sections 3 and 4.6 -> 30,533 cells.
Source (8.3 GB): https://datasets.cellxgene.cziscience.com/ed8cdda6-9985-4a62-933a-eee60b11cb18.h5ad
Usage: python make_reed_rq1.py <global.h5ad> <out_folder>"""
import sys, h5py, anndata as ad, pandas as pd, numpy as np
src, out = sys.argv[1:3]
DONORS = [1, 14, 15, 16, 18, 2, 20, 21]            # order of Section 4.9; donor i uses seed i
CAP = {'luminal': 2500, 'reference': 1000, 'other': 400}
f = h5py.File(src); o = ad.io.read_elem(f['obs']); o['row'] = np.arange(len(o))
o['donor'] = o.donor_id.astype(str).str.replace('HBCA_Donor_', '').astype(int)
BAD = ['Doublet', 'stripped_nuclei', 'DDC1', 'DDC2']
keep = ((o.risk_status == 'AR') & ~o.donor.isin([17, 37]) & ~o.level1.isin(BAD) & ~o.level2.isin(BAD)
        & ~o.sample_type.astype(str).str.contains('LASP-sorted'))
k = o[keep].copy(); ct = k.cell_type.astype(str)
k['group'] = 'other'; k.loc[ct.str.contains('luminal'), 'group'] = 'luminal'
k.loc[ct.str.contains('fibroblast|endotheli|perivascular|mural') | (k.level0 == 'Immune'), 'group'] = 'reference'
top8 = k[k.group == 'luminal'].groupby('donor').size().nlargest(8); assert set(top8.index) == set(DONORS), top8
rows = np.sort(np.concatenate([g.sample(n=min(CAP[n], len(g)), random_state=i).row.values
        for i, d in enumerate(DONORS) for n, g in k[k.donor == d].groupby('group')]))
assert len(rows) == 30533, len(rows)
cols = ['donor_id','group','risk_status','assay','cell_type','level0','level1','level2','tissue','development_stage','sex','sample_type','sampleID','n_counts','n_genes']
ob = k.set_index('row', drop=False).loc[rows, cols]; ob.index = o.index[rows]; ob.index.name = None
for c in ob.select_dtypes('category'): ob[c] = ob[c].cat.remove_unused_categories()
v = ad.io.read_elem(f['raw/var']).copy(); v['feature_id'] = v.index; v.index = v.feature_name.astype(str).values
a = ad.AnnData(ad.io.sparse_dataset(f['raw/X'])[rows].astype('float32'), obs=ob, var=v); a.var_names_make_unique()
a.uns['source'] = 'Reed et al. 2024, HBCA - global, CELLxGENE version ed8cdda6-9985-4a62-933a-eee60b11cb18; report v3.2 Sections 3 and 4.6'
a.write_h5ad(f'{out}/reed2024_selected_30533.h5ad', compression='gzip')
b = a[a.obs.group != 'luminal'].copy(); b.write_h5ad(f'{out}/reed2024_normals_{b.n_obs}.h5ad', compression='gzip')
