#!/usr/bin/env python3
"""mc_gel_stages_mass_<tag>.csv from mc_gel_curves_<tag>.csv: first stage at which the LCC holds at least half of the
ring mass (gel_mass) or of the rings (gel_node); -1 if never within the simulated stages.
Usage: python3 derive_mc_gel_stages.py TAG   (rouse_b2), run in the directory of mc_gel_curves_TAG.csv"""
import sys
import pandas as pd

tag = sys.argv[1]
c = pd.read_csv(f'mc_gel_curves_{tag}.csv')


def first(g, col):
    s = g.loc[g[col] >= 0.5, 'stage']
    return int(s.min()) if len(s) else -1


rows = [(nr, nl, t, first(g, 'mass_frac'), first(g, 'node_frac')) for (nr, nl, t), g in c.groupby(['Nring', 'Nlin', 'trial'])]
pd.DataFrame(rows, columns=['Nring', 'Nlin', 'trial', 'gel_mass', 'gel_node']).to_csv(f'mc_gel_stages_mass_{tag}.csv', index=False)
