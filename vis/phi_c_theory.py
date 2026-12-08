#!/usr/bin/env python3
# Self-consistent stage-1 theory for phi_C (fraction of cyclised mass in the gel), against the 200-run scan.
# A cycle of m precursors joins the gel if it threads >= 1 primary ring of the gel: P(m) = 1 - exp(-m lam_c rho_P),
# rho_P = 1 - exp(-phi_C lam_p). w(m) = mass fraction of the precursor mass in cycles of m precursors (cycle dumps).
# Usage (from 6_LigMC): [MODEL_TAG=rouse_b2] python3 vis/phi_c_theory.py -> md_rates/phi_c_theory[_TAG].csv
# (all scan points with 0.02 < f1 < 0.98; no suffix for the original rouse model)
import glob, os
import numpy as np, pandas as pd

A = 0.20927677484111143
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
TAG = os.environ.get('MODEL_TAG', 'rouse_b2')
OUT = os.path.join(ROOT, 'md_rates', 'phi_c_theory.csv' if TAG == 'rouse' else f'phi_c_theory_{TAG}.csv')


def cycle_weights(cycles_dir=os.path.join(ROOT, f'sweep_stage1_cycles200_{TAG}')):
    """{N_lin: w(m)}, the mass fraction of the precursor mass in cycles of m precursors (index m)."""
    W = {}
    for f in glob.glob(os.path.join(cycles_dir, 'nlin*.csv')):
        d = pd.read_csv(f)
        nl = int(d.nlin.iloc[0])
        m = np.concatenate([np.array(s.split(), int) // nl for s in d.lengths])
        c = np.bincount(m) * np.arange(m.max() + 1)
        W[nl] = c / c.sum()
    return W


def scan(phi_dir=os.path.join(ROOT, f'sweep_stage1_phi200_{TAG}')):
    """Stage-1 scan points with lambda_p, lambda_c and the primary-ring gel fraction rho_P."""
    fs = [f for f in glob.glob(os.path.join(phi_dir, 'nlin*.csv')) if sum(1 for _ in open(f)) > 1]
    d = pd.concat(pd.read_csv(f) for f in fs)
    d['lp'] = A * d.nring * d.mlin * d.nlin / d.L ** 3
    d['lc'] = A * d.nlin * d.mring * d.nring / d.L ** 3
    R, M = d.mring * d.nring, d.mlin * d.nlin
    d['rho_p'] = (d.mean_frac1 * (R + M) - d.phi_c * M) / R
    return d


def solve(w, lp, lc, iters=500):
    """phi_C from phi = sum_m w(m) (1 - exp(-m lc rho)), rho = 1 - exp(-phi lp), by fixed-point iteration."""
    ms = np.arange(len(w))
    phi = 0.5
    for _ in range(iters):
        rho = 1 - np.exp(-phi * lp)
        phi = (w * (1 - np.exp(-ms * lc * rho))).sum()
    return phi


def theory_table():
    W, d = cycle_weights(), scan()
    d = d[(d.mean_frac1 > 0.02) & (d.mean_frac1 < 0.98)].copy()
    d['phi_theory'] = [solve(W[int(r.nlin)], r.lp, r.lc) for r in d.itertuples()]
    d['w1'] = [W[int(n)][1] for n in d.nlin]
    d['mean_m'] = [(W[int(n)] * np.arange(len(W[int(n)]))).sum() for n in d.nlin]
    return d


if __name__ == '__main__':
    o = theory_table()
    o.to_csv(OUT, index=False)
    r = o.phi_theory - o.phi_c
    print(f'{len(o)} points: rms {np.sqrt((r ** 2).mean()):.4f}, max {r.abs().max():.3f}')
