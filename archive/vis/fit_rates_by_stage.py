#!/usr/bin/env python3
"""Do the MD reaction rates change with the ligation stage? Fits the rate laws of fit_rates.py (alpha = 1, nu = 1/2)
to the events of stage bins (md_rates/md_events_stage0.csv and md_events_stages1-50.csv, from md_event_rates.py),
with beta free and with beta fixed at the stage-0 value. Output: md_rates/fit_rates_by_stage.csv"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from fit_rates import HERE, intervals, fit

BINS = [(0, 0), (1, 5), (6, 15), (16, 30), (31, 50)]
ev = pd.concat([pd.read_csv(os.path.join(HERE, 'md_events_stage0.csv')).assign(stage=0),
                pd.read_csv(os.path.join(HERE, 'md_events_stages1-50.csv'))])
beta0 = None
rows = []
for k1, k2 in BINS:
    for nl in (None, 64, 96, 128, 160):
        sub = ev[(ev.stage >= k1) & (ev.stage <= k2) & ((ev.nlin == nl) if nl else True)]
        runs = intervals(sub)
        n_c, n_m = (sub.kind == 'close').sum(), (sub.kind == 'merge').sum()
        fx = dict(alpha=1.0, nu=0.5) if nl is None else dict(alpha=1.0, nu=0.5, beta=1.7522299426162582)
        if nl == 160:
            continue                       # one precursor per box: no merges, closure only at q = 160
        f = fit(runs, fx)
        rows.append(dict(stages=f'{k1}-{k2}', nlin=nl or 'all', closures=n_c, merges=n_m, beta=f['beta'][0], beta_se=f['beta'][1],
                         lc1=f['lc1'][0], lc1_se=f['lc1'][1], lc2=f['lc2'][0], lc2_se=f['lc2'][1], k2_MC=f['k2_MC']))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(HERE, 'fit_rates_by_stage.csv'), index=False)
