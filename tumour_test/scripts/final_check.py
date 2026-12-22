# Final design: 2 base mixtures per woman, 3 tumours, 3 controls. Resamples saved report-1 mixtures only.
import numpy as np,pandas as pd
d=pd.read_pickle('/home/claude/regner/noise.pkl');d=d[d.run=='A_full'];rng=np.random.default_rng(1);S=2000
for t in('copykat','scevan'):
    v=[g.lum.values for _,g in d[d.tool==t].groupby(['ds','donor'])];W=len(v)
    for name,r,nc in(('old plan',1,1),('new plan',2,3)):
        for fall in(0,5,10,20,25,30):
            T=np.stack([np.clip(x[rng.integers(0,len(x),(S,r*3))]-fall,0,100).mean(1) for x in v],1);C=np.stack([x[rng.integers(0,len(x),(S,r*nc))].mean(1) for x in v],1)
            ix=rng.integers(0,W,(500,W));D=(C-T)[:,ix].mean(2);lo,hi=np.percentile(D,[2.5,97.5],axis=1);b=np.percentile(T[:,ix].mean(2),2.5,axis=1)
            print(t,name,'true fall',fall,'| half',round((hi-lo).mean()/2,1),'| any clear fall %',round((lo>0).mean()*100,1),'| NEW partly %',round((lo>10).mean()*100,1),'| NEW not fixed %',round(((hi<10)&(b>5)).mean()*100,1))
