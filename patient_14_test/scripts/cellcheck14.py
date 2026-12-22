"""Test 2, checks 1 and 2 of LAB_AND_PATIENT_TEST_PLAN.md. No copy-number tool is run."""
import sys,glob,gzip,pickle,numpy as np,pandas as pd,scipy.io,scipy.sparse as sp
G='/home/claude/regner/'; lab=pd.read_csv(G+'matched_labels.csv')
import pandas as _p
def load(p):
    b=glob.glob(f"{G}raw/*_Patient_{ {141:'14_43E7BL',142:'14_43E7CL'}.get(p,str(p)+'_*') }_RNA_barcodes.tsv.gz")[0]; bc=[l.strip() for l in gzip.open(b,'rt')]
    f=_p.read_csv(b.replace('barcodes','features'),sep='\t',header=None); X=sp.csr_matrix(scipy.io.mmread(b.replace('barcodes.tsv','matrix.mtx')).T).astype(np.float32); return X,bc,f
L=_p.read_csv(G+'p14_labels.csv'); L['patient']=L.patient.replace({'Patient_14-1':'Patient_141','Patient_14-2':'Patient_142'}); allab=_p.concat([lab,L])
D={}
for p in(1,2,3,4,141,142):
    X,bc,f=load(p); l=allab[allab.patient==f'Patient_{p}']; ix=_p.Index(bc).get_indexer(l.barcode); assert (ix>=0).all()
    D[p]=(X[ix],l.barcode.values,l.cell_type_label.values,l.inferCNV.values); GID=f[0].values; SYM=f[1].values
pickle.dump((D,GID,SYM),open(G+'run3_cells.pkl','wb'))
LP,ML='Luminal_Progenitors','Mature_Luminal'
def norm(X):
    s=np.asarray(X.sum(1)).ravel(); Y=sp.diags(1e4/s)@X; Y=sp.csr_matrix(Y); Y.data=np.log1p(Y.data); return Y
rng=np.random.default_rng(0); res={}
for p in(141,142):
    X,bc,l,c=D[p]; print(f'\nPatient {p}: healthy luminal by authors rating',_p.Series(c[np.isin(l,[LP,ML])]).value_counts().to_dict(),'| by type',_p.crosstab(_p.Series(l)[np.isin(l,[LP,ML])],_p.Series(c)[np.isin(l,[LP,ML])]).to_dict('index'))
    H=[(D[w][0][D[w][2]==t],t) for w in(1,2,3,4) for t in(LP,ML)]; Hx=norm(sp.vstack([h[0] for h in H])); Ht=np.concatenate([[t]*h.shape[0] for h,t in H]); C=norm(X[l=='Luminal_BC']); me=norm(X[np.isin(l,[LP,ML])])
    hb=rng.random(Hx.shape[0])<.5; cb=rng.random(C.shape[0])<.5; B=sp.vstack([Hx[hb],C[cb]]).tocsc()  # genes and averages from the building half only
    m=np.asarray(B.mean(0)).ravel(); v=np.asarray(B.multiply(B).mean(0)).ravel()-m**2; g=np.argsort(-v)[:2000]
    A=np.vstack([np.asarray(Hx[hb&(Ht==t)][:,g].mean(0)).ravel() for t in(LP,ML)]+[np.asarray(C[cb][:,g].mean(0)).ravel()])
    def ok(Y):
        Z=Y[:,g].toarray(); Z=Z-Z.mean(1,keepdims=True); Z/=np.linalg.norm(Z,axis=1,keepdims=True)+1e-9; Q=A-A.mean(1,keepdims=True); Q/=np.linalg.norm(Q,axis=1,keepdims=True); R=Z@Q.T; return R[:,:2].max(1)>R[:,2]
    h,k,q=ok(Hx[~hb]),ok(C[~cb]),ok(me); print('check 1: held-out healthy pass %.1f%%, held-out cancer fail %.1f%%'%(100*h.mean(),100*(~k).mean()),'valid',h.mean()>=.95 and (~k).mean()>=.95)
    r=c[np.isin(l,[LP,ML])]; print(_p.crosstab(_p.Series(q,name='check1 pass'),_p.Series(r,name='rating')).to_string()); sup=q&(r=='low'); print('SUPPORTED',sup.sum()); res[p]=dict(barcodes=bc[np.isin(l,[LP,ML])][sup],valid=bool(h.mean()>=.95 and (~k).mean()>=.95))
pickle.dump(res,open(G+'run3_support.pkl','wb'))
