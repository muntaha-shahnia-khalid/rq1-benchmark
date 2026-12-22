import pickle,glob,sys,numpy as np,pandas as pd,warnings;warnings.filterwarnings('ignore')
sys.path[:0]=['/home/claude/rq1-benchmark','/home/claude/rq1-benchmark/scripts']
R={'Reed':'rq1-benchmark/results/{}_rerun/{}/mixtures','Kumar':'kumar/results/{}/{}/mixtures'}
rows=[]
for ds,p in R.items():
  for t in('copykat','scevan'):
    for run in('A_full','A_3k','B_full','B_3k'):
      for i,f in enumerate(sorted(glob.glob(p.format(t,run)+'/*/result.pkl'))):
        k=pickle.load(open(f,'rb')); x=k['real']; x=x[x.tool==t]
        if ds=='Reed' and t=='copykat' and run=='A_full' and i==0: print(x.to_string()); print({a:(b.shape if hasattr(b,'shape') else b) for a,b in k.items() if a!='real'})
        l=x[x.group=='real luminal']; h=x[x.group=='held-out reference']
        rows.append((ds,t,run,str(l.donor.iloc[0]),f.split('/')[-2],l.called.sum()/l.n.sum()*100,h.called.sum()/h.n.sum()*100,l.n.sum()))
d=pd.DataFrame(rows,columns='ds tool run donor mix lum held n'.split()); d.to_pickle('regner/noise.pkl')
a=d[d.run=='A_full']
for t,g in a.groupby('tool'):
  print('\n##',t); print(g.groupby(['ds','donor']).lum.agg(['mean','std','min','median','max']).round(1).to_string())
  w=np.sqrt(g.groupby(['ds','donor']).lum.var().mean()); b=g.groupby(['ds','donor']).lum.mean().std()
  print('within-woman SD',round(w,1),'between-women SD',round(b,1)); print('share of mixtures <5%',(g.lum<5).mean().round(3),'<50%',(g.lum<50).mean().round(3))
  print('mixtures <=20%:',(g.lum<=20).sum(),'of',len(g))
