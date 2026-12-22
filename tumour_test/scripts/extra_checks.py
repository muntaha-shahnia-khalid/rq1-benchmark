# Checks added AFTER reading the results (exploratory, do not decide the outcome)
import pandas as pd,numpy as np
r=pd.read_csv('/home/claude/regner/results_final/per_mixture.csv'); x=r[(r.share==30)&r.tool.isin(['copykat','scevan'])]
g=x.groupby(['tool','arm','person'])
print(g[['luminal_called','added_called']].mean().round(1)); print((x.assign(low=x.luminal_called<5,high=x.luminal_called>50).groupby(['tool','arm'])[['low','high']].sum()))
c=x[x.arm=='control']
for t,z in c.groupby('tool'): print(t,'control: added called >50 and own luminal <5:',((z.added_called>50)&(z.luminal_called<5)).sum(),'of',len(z),'| both >50',((z.added_called>50)&(z.luminal_called>50)).sum(),'| added<5',(z.added_called<5).sum())
a=x[x.arm=='tumour'].groupby(['tool','donor']).luminal_called.mean().unstack(0); b=c.groupby(['tool','donor']).luminal_called.mean().unstack(0); print((b-a).round(0).T.to_string())
