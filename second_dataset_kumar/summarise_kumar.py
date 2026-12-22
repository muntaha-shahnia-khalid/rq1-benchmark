"""Same summary as scripts/summarise_four_callers.py, for n donors, plus the four tests of TEST_PLAN.md."""
import pickle,sys; from pathlib import Path; import numpy as np,pandas as pd
H=Path('/home/claude/rq1-benchmark'); sys.path[:0]=[str(H),str(H/'scripts')]
from extra_stats import boot_diff,odds; from rq1.measure import _bootstrap_rates
def root(src,t,run):
    if src=='kumar': return Path('results')/({'copykat':'copykat','scevan':'scevan'}.get(t,'infercnvpy'))/run
T=('signal_threshold','infercnvpy_cluster','copykat','scevan'); R=('A_full','A_3k','B_full','B_3k'); N=9
real,fake,per,dep,ref=[],[],{},[],{}
for t in T:
    for run in R:
        pk=[pickle.loads(x.read_bytes()) for x in sorted(root('kumar',t,run).glob('mixtures/*/result.pkl'))]; assert len(pk)==90,(t,run,len(pk))
        x=pd.concat([k['real'] for k in pk]); tot=None; x=x[x.tool==t]; f=pd.concat([k['fakes'] for k in pk],ignore_index=True)
        key=tuple(f.base_cell+'|'+f.scenario+'|'+f.dosage.astype(str)); assert ref.setdefault('k',key)==key,'fake cells differ'
        l=x[x.group=='real luminal'].groupby('donor')[['n','called']].sum(); h=x[x.group=='held-out reference'][['n','called']].sum(); assert len(l)==N
        d=l.called/l.n; per[t,run]=d; rng=np.random.default_rng(0); b=[d.values[rng.integers(0,N,N)].mean() for _ in range(5000)]
        real.append({'caller':t,'run':run,'n_scored':int(l.n.sum()),'pct_called':100*l.called.sum()/l.n.sum(),'lo':100*np.percentile(b,2.5),'hi':100*np.percentile(b,97.5),'heldout_pct':100*h.called/h.n,**{k:100*v for k,v in d.items()}})
        r=_bootstrap_rates(f.assign(called=f[t]),['kind'],2000,0).set_index('kind'); dd,bd=boot_diff(f,t)
        fake.append({'caller':t,'run':run,**{f'{k}{s}':100*r.loc[k,c] for k in('control','healthy','cancer') for s,c in(('','rate'),('_lo','ci_low'),('_hi','ci_high'))},
          'healthy_minus_control':100*dd,'diff_lo':100*np.percentile(bd,2.5),'diff_hi':100*np.percentile(bd,97.5),'equivalent_within':100*np.abs(np.percentile(bd,[5,95])).max(),'burden_OR':odds(f,t,'burden','burden')})
        q=pd.qcut(f.base_counts.rank(method='first'),5,labels=False)+1; dep+=[{'caller':t,'run':run,'depth_fifth':k,'pct_called':100*g[t].mean()} for k,g in f.groupby(q)]
def ch(a,b):
    assert list(a.index)==list(b.index); e=(b-a).values*100; rng=np.random.default_rng(0); bs=[e[rng.integers(0,N,N)].mean() for _ in range(5000)]
    return {'points':e.mean(),'lo':np.percentile(bs,2.5),'hi':np.percentile(bs,97.5),'donors_lower':int((e<0).sum())}
chg=[{'caller':t,'change':n,**ch(per[t,a],per[t,b])} for t in T for a,b,n in(('A_full','A_3k','thinning, setting A'),('B_full','B_3k','thinning, setting B'),('A_full','B_full','luminal reference, full depth'))]
gap=[{'higher':h,'lower':l,**ch(per[l,'A_full'],per[h,'A_full'])} for h in T[2:] for l in T[:2]]
real,fake,chg,gap=map(pd.DataFrame,(real,fake,chg,gap)); out=Path('results/four_callers'); out.mkdir(exist_ok=True,parents=True)
for n,x in(('real_cells',real),('fake_cells',fake),('changes',chg),('caller_gaps',gap),('calls_by_read_depth',pd.DataFrame(dep))): x.to_csv(out/f'{n}.csv',index=False)
c=chg.set_index(['caller','change']); A=real[real.run=='A_full']
t1=bool(((A.pct_called>5)&(A.lo>5)).all()); t2=bool((gap.lo>0).all())
t3=all(c.loc[(t,'luminal reference, full depth'),'hi']<0 for t in T[:3]); t4=all(c.loc[(t,'thinning, setting A'),'hi']<0 for t in T[:2])
v='REPEATS' if all((t1,t2,t3,t4)) else 'PARTLY REPEATS' if t1 and t2 else 'DOES NOT REPEAT'
print('T1',t1,'T2',t2,'T3',t3,'T4',t4,'->',v); (out/'verdict.txt').write_text(f'T1 {t1}\nT2 {t2}\nT3 {t3}\nT4 {t4}\n{v}\n')
pd.set_option('display.width',250,'display.max_columns',40)
for x in(real,chg,gap,fake): print(x.round(2).to_string())
