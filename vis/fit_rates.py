#!/usr/bin/env python3
"""Fit the MC rate laws directly to the MD stage-0 events (md_rates/md_events_stage0.csv, from md_event_rates.py).

Model (time in tau, lengths in beads, V = 80^3 sigma^3):
  closure of a chain of length q:     c2 * q^-beta
  merge of a pair (i, j):             (c1 / V) * (i^-alpha + j^-alpha)(i^nu + j^nu)
Exact Poisson-process likelihood with the state replayed between events (event times = window midpoints).
The MC uses k1 = 1, so its k2 corresponds to c2 / c1 (both with lengths in beads).
Usage: python fit_rates.py [hazards]   -> md_rates/fit_rates.json, md_rates/hazards_{closure,merge}.csv
       ('hazards': only the hazard tables). Env RATE_EVENTS=<csv in md_rates> (default md_events_stage0.csv) and
       RATE_TAG=<suffix> fit another event set, e.g. later stages, into fit_rates_<tag>.json, hazards_*_<tag>.csv.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.optimize import minimize

HERE = os.path.join(os.path.dirname(__file__), '..', 'md_rates')
V = 80.0 ** 3
MRING = {256: 222, 512: 78, 768: 42, 1024: 27}   # primary rings per L = 80 box


def volume(nr, nl, ml, k):
    """MD box volume during ligation stage k (0-based): rescaled after each stage at fixed monomer density."""
    R, M = MRING[nr] * nr, ml * nl
    return V * (R + (k + 1) * M) / (R + M)


def intervals(ev):
    """Replay each run: list of (dt, lengths of chains present) and the event list (kind, li, lj)."""
    out = []
    keys = ['nring', 'nlin', 'mlin', 'rep'] + (['stage'] if 'stage' in ev else [])
    for key, g in ev.groupby(keys):
        nr, nl, ml = key[:3]
        vol = volume(nr, nl, ml, key[4] if len(key) > 4 else 0)
        g = g.sort_values('t', kind='stable')
        chains = [nl] * ml; t0 = 0.0
        ivs, evs = [], []
        for r in g.itertuples():
            if r.t > t0 and chains:
                ivs.append((r.t - t0, tuple(chains)))
            t0 = r.t
            if r.kind == 'close':
                chains.remove(r.li); evs.append(('c', r.li, 0))
            elif r.kind == 'merge':
                chains.remove(r.li); chains.remove(r.lj); chains.append(r.li + r.lj); evs.append(('m', r.li, r.lj))
        out.append(dict(nring=nr, nlin=nl, ivs=ivs, evs=evs, complete=not chains, V=vol))
    return out


def kernel(i, j, a, nu):
    return (i ** -a + j ** -a) * (i ** nu + j ** nu)


def negll(p, runs, fixed):
    q = dict(zip(['lc2', 'beta', 'lc1', 'alpha', 'nu'], p)); q.update(fixed)
    c2, c1 = np.exp(q['lc2']), np.exp(q['lc1'])
    ll = 0.0
    for r in runs:
        for kind, i, j in r['evs']:
            ll += np.log(c2 * i ** -q['beta']) if kind == 'c' else np.log(c1 / r['V'] * kernel(i, j, q['alpha'], q['nu']))
        for dt, ch in r['ivs']:
            ch = np.array(ch, float)
            rate = (c2 * ch ** -q['beta']).sum()
            if len(ch) > 1:
                I, J = np.triu_indices(len(ch), 1)
                rate += (c1 / r['V'] * kernel(ch[I], ch[J], q['alpha'], q['nu'])).sum()
            ll -= dt * rate
    return -ll


def fit(runs, fixed):
    names = [n for n in ['lc2', 'beta', 'lc1', 'alpha', 'nu'] if n not in fixed]
    x0 = dict(lc2=np.log(0.2), beta=2.0, lc1=np.log(1.0), alpha=0.5, nu=0.5)
    f = lambda p: negll(p, runs, fixed) if False else negll_named(p, names, runs, fixed)
    res = minimize(f, [x0[n] for n in names], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4))
    # numerical Hessian for standard errors
    h = 1e-3; n = len(names); H = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            e_a, e_b = np.eye(n)[a] * h, np.eye(n)[b] * h
            H[a, b] = (f(res.x + e_a + e_b) - f(res.x + e_a - e_b) - f(res.x - e_a + e_b) + f(res.x - e_a - e_b)) / (4 * h * h)
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    out = {nm: (float(v), float(s)) for nm, v, s in zip(names, res.x, se)}
    out.update({k: (v, 0.0) for k, v in fixed.items()})
    out['nll'] = float(res.fun); out['n_par'] = n
    out['k2_MC'] = float(np.exp(out['lc2'][0] - out['lc1'][0]))
    return out


def negll_named(p, names, runs, fixed):
    q = dict(fixed); q.update(zip(names, p))
    return negll([q['lc2'], q['beta'], q['lc1'], q['alpha'], q['nu']], runs, {})


def closure_hazards(runs):
    rows = []
    for r in runs:
        exp = {}
        for dt, ch in r['ivs']:
            for q in ch: exp[q] = exp.get(q, 0.0) + dt
        cnt = {}
        for k, i, _ in r['evs']:
            if k == 'c': cnt[i] = cnt.get(i, 0) + 1
        for q in exp:
            rows.append((r['nring'], r['nlin'], q, cnt.get(q, 0), exp[q]))
    h = pd.DataFrame(rows, columns=['nring', 'nlin', 'q', 'events', 'exposure']).groupby(['nring', 'nlin', 'q']).sum().reset_index()
    h['rate'] = h.events / h.exposure
    return h


def merge_hazards(runs):
    """Merges of (i, j) pairs (i <= j) per unit pair exposure, sum over time of n_i n_j / V (n_i (n_i - 1) / 2V if i = j)."""
    rows = []
    for r in runs:
        exp, cnt = {}, {}
        for dt, ch in r['ivs']:
            ls, ns = np.unique(ch, return_counts=True)
            for a in range(len(ls)):
                for b in range(a, len(ls)):
                    pairs = ns[a] * (ns[a] - 1) / 2 if a == b else ns[a] * ns[b]
                    if pairs:
                        exp[(ls[a], ls[b])] = exp.get((ls[a], ls[b]), 0.0) + dt * pairs / r['V']
        for k, i, j in r['evs']:
            if k == 'm':
                key = (min(i, j), max(i, j)); cnt[key] = cnt.get(key, 0) + 1
        for key in exp:
            rows.append((r['nring'], r['nlin'], *key, cnt.get(key, 0), exp[key]))
    h = pd.DataFrame(rows, columns=['nring', 'nlin', 'i', 'j', 'events', 'exposure']).groupby(['nring', 'nlin', 'i', 'j']).sum().reset_index()
    h['rate'] = h.events / h.exposure
    return h


def main():
    ev = pd.read_csv(os.path.join(HERE, os.environ.get('RATE_EVENTS', 'md_events_stage0.csv')))
    tag = os.environ.get('RATE_TAG', '')
    sfx = f'_{tag}' if tag else ''
    runs = intervals(ev)
    print(len(runs), 'runs,', sum(not r['complete'] for r in runs), 'incomplete (open chains at stage end; exposure kept)')
    closure_hazards(runs).to_csv(os.path.join(HERE, f'hazards_closure{sfx}.csv'), index=False)
    merge_hazards(runs).to_csv(os.path.join(HERE, f'hazards_merge{sfx}.csv'), index=False)
    if sys.argv[1:] == ['hazards']:
        return
    fits = {}
    models = {'current (alpha=nu=1/2, beta=2)': dict(alpha=0.5, nu=0.5, beta=2.0),
              'beta free (alpha=nu=1/2)': dict(alpha=0.5, nu=0.5),
              'alpha, beta free (nu=1/2)': dict(nu=0.5),
              'Rouse (alpha=1, nu=1/2, beta=2)': dict(alpha=1.0, nu=0.5, beta=2.0),
              'Rouse merge, beta free (alpha=1, nu=1/2)': dict(alpha=1.0, nu=0.5)}
    for name, fx in models.items():
        fits[name] = fit(runs, fx)
        print(name, {k: (round(v[0], 3), round(v[1], 3)) if isinstance(v, tuple) else round(v, 3) for k, v in fits[name].items()})
    for nr in (256, 512, 768, 1024):
        sub = [r for r in runs if r['nring'] == nr]
        fits[f'nring {nr}: alpha, beta free'] = f = fit(sub, dict(nu=0.5))
        print(f'nring {nr}', {k: (round(v[0], 3), round(v[1], 3)) if isinstance(v, tuple) else round(v, 3) for k, v in f.items()})
    json.dump(fits, open(os.path.join(HERE, f'fit_rates{sfx}.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
