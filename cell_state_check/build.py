"""Cell-state check: one row per (real luminal cell x mixture x caller x setting). Saved calls only; no caller is run."""
import glob,numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
PROLIF=['MKI67','TOP2A','CCNB1','CDK1','BIRC5','UBE2C','CENPF','TPX2','NUSAP1','PCNA','MCM2','MCM3','MCM5','TYMS','RRM2','CCNE2','CDC20','AURKA','PLK1','KIAA0101']
def covs(path,label):
    a=ad.read_h5ad(path); X=sp.csr_matrix(a.X); tot=np.asarray(X.sum(1)).ravel(); ng=np.asarray((X>0).sum(1)).ravel()
    sym=(a.var['feature_name'] if 'feature_name' in a.var else pd.Series(a.var_names,index=a.var_names)).astype(str).values
    ix=[i for i,s in enumerate(sym) if s in PROLIF]; L=X[:,ix].multiply(1e4/tot[:,None]).tocsr(); L.data=np.log1p(L.data)
    print(label,'proliferation genes found',len(ix))
    return pd.DataFrame({'umi':tot,'genes':ng,'prolif':np.asarray(L.mean(1)).ravel()},index=a.obs_names.astype(str))
C={'Reed':covs('/home/claude/rq1-benchmark/data/reed2024_selected_30533.h5ad','Reed'),'Kumar':covs('/home/claude/kumar/kumar2023_selected.h5ad','Kumar')}
SRC={('Reed','copykat'):'/home/claude/rq1-benchmark/results/copykat_rerun',('Reed','scevan'):'/home/claude/rq1-benchmark/results/scevan_rerun',
     ('Kumar','copykat'):'/home/claude/kumar/results/copykat',('Kumar','scevan'):'/home/claude/kumar/results/scevan',('Kumar','infercnvpy'):'/home/claude/kumar/results/infercnvpy'}
out=[]
for (ds,src),root in SRC.items():
    for run in('A_full','A_3k','B_full','B_3k'):
        fs=sorted(glob.glob(f'{root}/{run}/mixtures/*/cells.pkl.gz')); assert fs,(ds,src,run)
        for f in fs:
            c=pd.read_pickle(f); mix=f.split('/')[-2]
            tools=[t for t in('copykat','scevan','signal_threshold','infercnvpy_cluster') if t in c]
            if src=='copykat' and ds=='Reed':  # recompute the signal threshold exactly as in rq1/callers.py
                null=((c.role=='reference')&(c.ref_split=='heldout'))|(c.ref_split=='heldout_luminal')
                c['signal_threshold']=(c.cna_signal>np.percentile(c.cna_signal[null],99.0)).astype(float); tools.append('signal_threshold')
            if src=='scevan' and 'copykat' in tools: tools.remove('copykat')
            if src=='copykat': tools=[t for t in tools if t!='scevan']
            r=c[(c.role=='luminal')&(~c.is_fake.astype(bool))]
            for t in tools:
                z=r[[t,'source_cell','cell_type']].dropna(subset=[t]).rename(columns={t:'called'})
                z['caller']=t; z['dataset']=ds; z['setting']=run[0]; z['depth']='original' if 'full' in run else 'thinned'; z['mixture']=f'{run}/{mix}'; z['donor']=mix.rsplit('_',1)[0]
                out.append(z)
d=pd.concat(out,ignore_index=True); d['source_cell']=d.source_cell.astype(str)
cv=pd.concat([C['Reed'].assign(dataset='Reed'),C['Kumar'].assign(dataset='Kumar')]).reset_index(names='source_cell')
d=d.merge(cv,on=['dataset','source_cell'],how='left'); print('unmatched',d.umi.isna().sum(),'rows',len(d))
d['subtype']=np.where(d.cell_type.str.contains('hormone|lumhr',case=False),'LumHR',np.where(d.cell_type.str.contains('secretory|lumsec',case=False),'LumSec','other'))
print(d.groupby(['dataset','caller','setting','depth']).agg(n=('called','size'),rate=('called','mean'),mixtures=('mixture','nunique')).round(3).to_string())
print(d.subtype.value_counts().to_dict()); d.to_pickle('cells.pkl')
