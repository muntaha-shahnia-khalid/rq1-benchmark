"""Build the inputs of TUMOUR_TEST_PLAN.md (commit 4929a5a). No caller is run here (the pre-screen inside
build_donor_mixtures is the report-1 step that recreates the same mixtures)."""
import sys,pickle,glob,gzip,itertools,logging
H='/home/claude/rq1-benchmark'; sys.path.insert(0,H)
import numpy as np,pandas as pd,anndata as ad,scipy.io,scipy.sparse as sp
from pathlib import Path
from rq1.data import select_donors
from rq1.mixing import build_donor_mixtures
from rq1.scenarios import DEFAULT_DOSAGES,build_conditions,build_scenarios
O=Path('/home/claude/regner/run/input'); O.mkdir(parents=True,exist_ok=True)
SETS={'Reed':(f'{H}/data/reed2024_selected_30533.h5ad',[f'HBCA_Donor_{i}' for i in(1,14,15,16,18,2,20,21)],f'{H}/results/copykat_rerun/A_full/mixtures'),
      'Kumar':('/home/claude/kumar/kumar2023_selected.h5ad',['P101','P105','P106','P108','P110','P111','P112','P97','P99'],'/home/claude/kumar/results/copykat/A_full/mixtures')}
# --- Regner cells
lab=pd.read_csv('/home/claude/regner/matched_labels.csv'); PE={}
for p in(6,12,13,1,2,3,4):
    b=glob.glob(f'/home/claude/regner/raw/*_Patient_{p}_*_RNA_barcodes.tsv.gz')[0]
    bc=[l.strip() for l in gzip.open(b,'rt')]; f=pd.read_csv(b.replace('barcodes','features'),sep='\t',header=None)
    X=sp.csr_matrix(scipy.io.mmread(b.replace('barcodes.tsv','matrix.mtx')).T)
    want={6:['Basal-like_BC'],12:['Luminal_BC'],13:['Luminal_BC']}.get(p,['Luminal_Progenitors','Mature_Luminal'])
    l=lab[(lab.patient==f'Patient_{p}')&lab.cell_type_label.isin(want)]
    ix=pd.Index(bc).get_indexer(l.barcode); assert (ix>=0).all() and len(set(ix))==len(ix)
    PE[p]=(X[ix].astype(np.float32),l.barcode.values,l.cell_type_label.values); GID=f[0].values
    print('Patient',p,len(ix),'cells')
assert {k:v[0].shape[0] for k,v in PE.items()}=={6:2453,12:6399,13:2250,1:1791,2:4496,3:1072,4:2297}
pos={g:i for i,g in enumerate(GID)}; assert len(pos)==len(GID)
# --- base mixtures
conds=build_conditions(build_scenarios(n_combos=3,all_combos=False,seed=0),list(DEFAULT_DOSAGES))
pick=np.random.default_rng(0); jobs=[]; CT=list(itertools.combinations((1,2,3,4),3))
# every set of 3 of 4 healthy women about equally often; order drawn with seed 0
sets=np.random.default_rng(0).permutation([i%4 for i in range(34)]); ones=np.random.default_rng([0,1]).permutation([i%4 for i in range(17)]); k=w=0
for ds,(path,donors,old) in SETS.items():
    a=ad.read_h5ad(path); fid=a.var['feature_id'].astype(str).str.split('.').str[0]
    a=select_donors(a,donors=donors); assert a.uns['rq1_donors']==donors
    m=fid.isin(pos).values; rg=np.array([pos[g] for g in fid[m]]); print(ds,'shared genes',m.sum(),'of',len(m))
    assert (a.var_names==fid.index).all()
    for di,d in enumerate(donors):
        two=sorted(pick.choice(10,2,replace=False).tolist()); first=two[int(pick.integers(2))]
        gen=build_donor_mixtures(a[a.obs.donor==d].copy(),conds,0.03,3,600,300,100,seed=di)
        for mi,(mix,fm) in enumerate(gen):
            if mi not in two: continue
            s=pd.read_pickle(f'{old}/{d}_{mi:03d}/cells.pkl.gz')
            for c in('orig_name','source_cell','role','ref_split'): assert list(s[c].astype(str))==list(mix.obs[c].astype(str)),(d,mi,c)
            assert np.allclose(s.total_counts.astype(float),mix.obs.total_counts.astype(float))
            mix=mix[:,m].copy(); mix.obs['added']=''; bid=f'{d}_{mi:03d}'
            mix.obs=mix.obs[['orig_name','source_cell','cell_type','role','ref_split','is_fake','total_counts','donor','added']]
            pickle.dump((mix,rg),open(O/f'{bid}.pkl','wb'))
            c3=CT[sets[k]]; k+=1; isf=mi==first
            jobs.append((ds,d,mi,'none',0,0))
            jobs+=[(ds,d,mi,'tumour',p,30) for p in(6,12,13)]+[(ds,d,mi,'control',p,30) for p in c3]
            if isf:
                o=(1,2,3,4)[ones[w]]; w+=1
                jobs+=[(ds,d,mi,'tumour',p,s_) for s_ in(10,50) for p in(6,12,13)]+[(ds,d,mi,'control',o,s_) for s_ in(10,50)]
        print(d,two,'first',first)
j=pd.DataFrame(jobs,columns='dataset donor mixture arm person share'.split())
j['prio']=j.share.map({30:0,0:1,10:2,50:3}); j=j.sort_values(['prio','donor','mixture'],kind='stable').drop(columns='prio'); j.to_csv(O.parent/'jobs.csv',index=False)
pickle.dump(PE,open(O/'regner.pkl','wb')); print(len(j)); print(pd.crosstab([j.arm,j.person],j.share))
