"""RQ1 spike-in benchmark: how often do copy-number-based cancer callers call
healthy-pattern aneuploid breast luminal cells malignant?

Modules
-------
genome     gene positions and chromosome arms (hg38)
data       Step 1: choose donors, luminal base cells and the normal reference
scenarios  Step 2: the arm-change scenarios and dosages
spikein    Step 3: count-level gains and losses
mixing     Step 4: put fake cells back among real cells at a low rate
callers    Step 5: signal threshold, infercnvpy clusters, CopyKAT, SCEVAN
measure    Step 6: rates, two-level bootstrap CIs, logistic regression
checks     Step 7: did the spike-in work; are unchanged copies left alone
report     Step 8: figures and tables
"""

__version__ = "0.1.0"
