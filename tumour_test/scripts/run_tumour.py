"""Run one caller group over run/jobs.csv. Finished mixtures are saved, so it resumes. Calls are saved, never printed."""
import sys,pickle,time,shutil,resource; H='/home/claude/rq1-benchmark'; sys.path.insert(0,H)
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
from pathlib import Path; from functools import lru_cache
from rq1.callers import call_mixture
B=Path('/home/claude/regner/run'); RS='/home/claude/mm/root/envs/r/bin/Rscript'
TOOLS={'infercnvpy':('signal_threshold','infercnvpy_cluster'),'copykat':('copykat',),'scevan':('scevan',)}
PE=pickle.load(open(B/'input/regner.pkl','rb'))
@lru_cache(2)
def base(b): return pickle.load(open(B/f'input/{b}.pkl','rb'))
def make(d,mi,arm,p,share):
    mix,rg=base(f'{d}_{mi:03d}'); mix=mix.copy()
    if arm=='none': return mix
    n=round(share/(100-share)*mix.n_obs); X,bc,lab=PE[p]
    # one order per base mixture and person (seed 0), so the 10% cells are part of the 30% cells, and those of the 50% cells
    r=np.random.default_rng([0,mi,p]+[ord(c) for c in d]).permutation(X.shape[0])[:n]; assert len(r)==n
    Y=X[r][:,rg]; o=pd.DataFrame({'orig_name':[f'add_{arm}_P{p}_{i:04d}' for i in range(n)],'source_cell':bc[r],'cell_type':lab[r],'role':'luminal','ref_split':'',
        'is_fake':False,'total_counts':np.asarray(Y.sum(1)).ravel(),'donor':f'Regner_P{p}','added':arm},index=[f'c{mix.n_obs+i:06d}' for i in range(n)])
    return ad.AnnData(X=sp.vstack([sp.csr_matrix(mix.X),Y]).tocsr(),obs=pd.concat([mix.obs,o]),var=mix.var.copy())
if __name__=='__main__':
    T=sys.argv[1]; jobs=pd.read_csv(B/'jobs.csv')
    if len(sys.argv)>2: jobs=jobs[::-1]  # second worker starts from the end
    for q in jobs.itertuples():
        name=f'{q.donor}_{q.mixture:03d}_{q.arm}_P{q.person}_{q.share}'; out=B/T/f'{name}.pkl.gz'; out.parent.mkdir(exist_ok=True)
        if out.exists(): continue
        for k in(1,2):
            try:
                t=time.time(); mix=make(q.donor,q.mixture,q.arm,q.person,q.share); wd=B/'work'/f'{T}{len(sys.argv)}_{name}'; shutil.rmtree(wd,ignore_errors=True)
                calls,_=call_mixture(mix,tools=TOOLS[T],workdir=wd,rscript=RS,n_cores=1,seed=0)
                r=mix.obs.join(calls); tmp=out.with_name(f'tmp{len(sys.argv)}_'+out.name); r.to_pickle(tmp); tmp.rename(out); shutil.rmtree(wd,ignore_errors=True)
                with open(B/f'{T}.log','a') as f: f.write(f'{time.strftime("%F %T")} {name} cells={mix.n_obs} sec={time.time()-t:.0f} childGB={resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6:.2f}\n')
                break
            except Exception as e:
                with open(B/f'{T}.log','a') as f: f.write(f'{time.strftime("%F %T")} {name} FAILED try {k}: {str(e)[-600:]}\n')
        else: (B/f'STOP_{T}').write_text(name); sys.exit(1)
    (B/f'{T}.done{len(sys.argv)}').touch()
