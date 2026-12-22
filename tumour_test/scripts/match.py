import pandas as pd, numpy as np, scipy.io, scipy.sparse as sp, glob, gzip
d=pd.read_pickle('/home/claude/cand/s2a.pkl')
M={'EPCAM':0,'KRT8':0,'KRT18':0,'KRT5':0,'KRT14':0,'ESR1':0,'PTPRC':0,'COL1A1':0,'PECAM1':0,'CD3D':0}
out=[];mk=[]
for s,p in [('4C2E5L','Patient_6'),('44F0AL','Patient_12'),('3D388L','Patient_13'),('49758L','Patient_1'),('49CFCL','Patient_2'),('4AF75L','Patient_3'),('4B146L','Patient_4')]:
    b=glob.glob(f'/home/claude/regner/raw/*{p}_{s}_RNA_barcodes.tsv.gz')[0]
    bc=[l.strip() for l in gzip.open(b,'rt')]
    ft=pd.read_csv(b.replace('barcodes','features'),sep='\t',header=None)
    X=scipy.io.mmread(b.replace('barcodes.tsv','matrix.mtx')).tocsc()
    g=ft[1].values if ft.shape[1]>1 else ft[0].values
    keep=np.asarray((X>0).sum(1)).ravel()>=3; X=X[keep]; g=g[keep]
    integer=bool(np.all(X.data==np.round(X.data)))
    n=np.asarray(X.sum(0)).ravel(); nf=np.asarray((X>0).sum(0)).ravel()
    mt=np.asarray(X[[i for i,x in enumerate(g) if str(x).startswith('MT-')]].sum(0)).ravel()/n*100
    f=pd.DataFrame({'gb':bc,'n':n.astype(int),'nf':nf,'mt':np.round(mt,6),'ord':range(len(bc))})
    t=d[d['sample']==s].reset_index(drop=True).reset_index(names='row')
    t['mt']=t['percent.mt'].round(6)
    j=t.merge(f,left_on=['nCount_RNA','nFeature_RNA','mt'],right_on=['n','nf','mt'],how='left')
    c=j.groupby('row').gb.agg(lambda x:x.notna().sum())
    uniq=set(c[c==1].index); j1=j[j.row.isin(uniq)]
    has=t.barcode.notna().all()
    agree=(j1.barcode==j1.gb).mean() if has else np.nan
    print(p,'genes',X.shape[0],'file cells',len(bc),'table',len(t),'unique',len(uniq),'none',(c==0).sum(),'tied',(c>1).sum(),'| file cells used twice',j1.gb.duplicated().sum(),'| integer',integer,'| ID agree',agree,'| same order',bool((np.diff(j1.sort_values('row').ord)>0).all()),'| maxmt',round(t.mt.max(),1))
    idx=[list(g).index(m) for m in M]
    E=(X[idx][:,j1.ord.values.astype(int)].multiply(1e4/n[j1.ord.values.astype(int)])).toarray()
    e=pd.DataFrame((E>0).T*100,columns=list(M)); e['label']=j1.cell_type_label.values; e['p']=p
    mk.append(e); out.append(j1[['patient','sample','gb','cell_type_label','inferCNV','nCount_RNA']].rename(columns={'gb':'barcode'}))
pd.concat(out).to_csv('/home/claude/regner/matched_labels.csv',index=False)
e=pd.concat(mk)
print(e.drop(columns='p').groupby('label').mean().round(0).astype(int).to_string())
q=e[(e.label.isin(['Mature_Luminal','Luminal_Progenitors'])&e.p.isin([f'Patient_{i}' for i in range(1,5)]))|(e.label.isin(['Luminal_BC','Basal-like_BC'])&e.p.isin(['Patient_6','Patient_12','Patient_13']))]
t=q.groupby(['p','label']);x=t.mean().round(0).astype(int);x['n']=t.size();print(x.to_string())
