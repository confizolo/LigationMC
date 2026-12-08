#!/usr/bin/env python3
"""Profile likelihoods of the MD stage-0 events (md_rates/md_events_stage0.csv) in the merge exponent alpha and the
closure exponent beta. The log-likelihood of fit_rates.py separates into a closure part (c2, beta) and a merge part
(c1, alpha) with nu = 1/2, and each prefactor is maximised analytically, c = n_events / integrated hazard shape.
Usage: python profile_rates.py -> md_rates/profile_alpha.csv, md_rates/profile_beta.csv (dNLL from the minimum)."""
import os
import numpy as np, pandas as pd
from fit_rates import HERE, intervals

NU = 0.5


def main():
    runs = intervals(pd.read_csv(os.path.join(HERE, 'md_events_stage0.csv')))
    # closure: sum over intervals of dt * q^-beta for every chain, and the closing lengths
    cl_q, cl_dt = [], []
    for r in runs:
        for dt, ch in r['ivs']:
            cl_q.extend(ch); cl_dt.extend([dt] * len(ch))
    cl_q, cl_dt = np.array(cl_q, float), np.array(cl_dt)
    qe = np.array([i for r in runs for k, i, _ in r['evs'] if k == 'c'], float)
    # merge: pair exposure per (i, j) of distinct lengths (dt * pairs / V), and the merging pairs
    pe = {}
    for r in runs:
        for dt, ch in r['ivs']:
            ls, ns = np.unique(ch, return_counts=True)
            for a in range(len(ls)):
                for b in range(a, len(ls)):
                    pairs = ns[a] * (ns[a] - 1) / 2 if a == b else ns[a] * ns[b]
                    if pairs:
                        pe[(ls[a], ls[b])] = pe.get((ls[a], ls[b]), 0.0) + dt * pairs / r['V']
    pi, pj = (np.array([k[n] for k in pe], float) for n in (0, 1))
    pw = np.array(list(pe.values()))
    me = np.array([(i, j) for r in runs for k, i, j in r['evs'] if k == 'm'], float)
    K = lambda i, j, a: (i ** -a + j ** -a) * (i ** NU + j ** NU)

    def nll_beta(b):
        c2 = len(qe) / (cl_dt * cl_q ** -b).sum()
        return -(len(qe) * np.log(c2) - b * np.log(qe).sum()) + len(qe)

    def nll_alpha(a):
        c1 = len(me) / (pw * K(pi, pj, a)).sum()
        return -(len(me) * np.log(c1) + np.log(K(me[:, 0], me[:, 1], a)).sum()) + len(me)

    for name, f, grid in [('beta', nll_beta, np.linspace(1.3, 2.3, 101)), ('alpha', nll_alpha, np.linspace(0.2, 1.6, 141))]:
        v = np.array([f(x) for x in grid])
        d = pd.DataFrame({name: grid, 'dnll': v - v.min()})
        d.to_csv(os.path.join(HERE, f'profile_{name}.csv'), index=False)
        lo, hi = grid[d.dnll <= 0.5][[0, -1]]
        print(f'{name}: min at {grid[v.argmin()]:.3f}, 1-sigma [{lo:.3f}, {hi:.3f}];',
              ' '.join(f'dNLL({x})={f(x) - v.min():.1f}' for x in ((0.5, 1.0) if name == 'alpha' else (1.75, 2.0))))


if __name__ == '__main__':
    main()
