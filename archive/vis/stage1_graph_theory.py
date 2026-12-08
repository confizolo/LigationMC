#!/usr/bin/env python3
"""Parameter-free prediction of the stage-1 gel mass fraction from the stage-1 cycle lengths.

The MC links a new ring (cycle) of length l to every existing ring of length n with probability 1 - exp(-A n l / V)
(primaries and earlier cycles; primaries are never linked to each other). This is a rank-1 (Norros-Reittu) random
graph, whose giant component follows from a branching process: a node of length x belongs to the giant component
with probability rho(x) = 1 - exp(-x u), where u is the 'field' of the nodes it can link to,
    primary:  u_P = (A / V) sum_cycles l rho(l)
    cycle:    u_C = (A / V) [M_ring N_ring rho_P + sum_cycles l rho(l)].
Gel mass fraction = (M_ring N_ring rho_P + sum_cycles l rho(l)) / (M_ring N_ring + M_lin N_lin).
Inputs: cycle lengths (vis/stage1_dump_cycles.jl) and A, V; nothing is fitted.
Usage: python3 vis/stage1_graph_theory.py CYCLES_GLOB SCAN_GLOB OUT_CSV
"""
import glob
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, '.')
A = 0.20927677484111143
L = 800.0
V = L ** 3


def giant_fraction(l, nring, mring, iters=500):
    rp, rc = 1.0, np.ones_like(l, dtype=float)
    for _ in range(iters):
        sc = (A / V) * np.sum(l * rc)
        uP, uC = sc, sc + (A / V) * mring * nring * rp
        rp_new, rc_new = 1 - np.exp(-nring * uP), 1 - np.exp(-l * uC)
        if abs(rp_new - rp) < 1e-10 and np.max(np.abs(rc_new - rc)) < 1e-10:
            rp, rc = rp_new, rc_new
            break
        rp, rc = rp_new, rc_new
    return (mring * nring * rp + np.sum(l * rc)) / (mring * nring + np.sum(l))


def main():
    cyc = pd.concat(pd.read_csv(f) for f in glob.glob(sys.argv[1]))
    scan = pd.concat(pd.read_csv(f) for f in glob.glob(sys.argv[2]))
    rows = []
    for nlin, c in cyc.groupby('nlin'):
        lens = [np.array(s.split(), dtype=float) for s in c.lengths]
        s = scan[scan.nlin == nlin]
        for _, r in s.iterrows():
            f = np.mean([giant_fraction(l, r.nring, r.mring) for l in lens])
            rows.append((nlin, r.mlin, r.nring, r.mring, r.mean_frac1, f))
    out = pd.DataFrame(rows, columns=['nlin', 'mlin', 'nring', 'mring', 'f_sim', 'f_theory'])
    out.to_csv(sys.argv[3], index=False)
    m = (out.f_sim > 0.1) & (out.f_sim < 0.95)
    print(f'{len(out)} points; rms(f_sim - f_theory) = {np.sqrt(((out.f_sim - out.f_theory) ** 2).mean()):.3f} '
          f'(0.1 < f < 0.95: {np.sqrt(((out.f_sim - out.f_theory)[m] ** 2).mean()):.3f})')


if __name__ == '__main__':
    main()
