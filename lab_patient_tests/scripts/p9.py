import pandas as pd,numpy as np,scipy.io,gzip,glob
d=pd.read_pickle('/home/claude/cand/s2a.pkl');t=d[d.patient=='Patient_9']
b=glob.glob('/home/claude/regner/raw/*Patient_9_*barcodes*')[0];bc=[l.strip() for l in gzip.open(b,'rt')];print('IDs found',t.barcode.isin(bc).sum(),'of',len(t))
t[['patient','sample','barcode','cell_type_label','inferCNV','nCount_RNA']].to_csv('/home/claude/regner/p9_labels.csv',index=False)
