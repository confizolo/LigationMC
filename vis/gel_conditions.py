"""Onset (lambda_p lambda_c <m>_w = 1) and half-gel (lambda_p sum_m w(m)(1-exp(-m lambda_c/2)) = ln 2) lines vs the
simulated stage-1 boundary (f1 = 1/2), beta = 2 model. Run from 6_LigMC with MODEL_TAG=rouse_b2."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'vis'); sys.path.insert(0, '../paper_figures')
from phi_c_theory import cycle_weights, scan, solve
t = pd.read_csv('md_rates/phi_c_theory_rouse_b2.csv')
# scaling at fixed c/c*: lambda_p = Ap N_ring / sqrt(N_lin), lambda_c = Ac N_lin / sqrt(N_ring)
Ap = (t.lp * np.sqrt(t.nlin) / t.nring); Ac = (t.lc * np.sqrt(t.nring) / t.nlin)
print(f'Ap = {Ap.mean():.4e} (rel sd {Ap.std()/Ap.mean():.1e}), Ac = {Ac.mean():.4e} (rel sd {Ac.std()/Ac.mean():.1e}), Ap*Ac = {Ap.mean()*Ac.mean():.4e}')
Ap, Ac = Ap.mean(), Ac.mean()
W = cycle_weights()
k = next(iter(W)); print('cycle_weights key example:', k, type(W[k]))
rows = []
for nl in sorted(W):
    w = W[nl]                                   # expected: dict or array m -> mass fraction
    if isinstance(w, dict): ms, ws = np.array(list(w.keys()), float), np.array(list(w.values()), float)
    else: ms, ws = np.arange(len(w), dtype=float), np.asarray(w, float)   # index = m (entry 0 is empty)
    ws = ws / ws.sum(); mw = (ms * ws).sum()
    on = (1 / (Ap * Ac * mw * np.sqrt(nl))) ** 2           # Ap Ac sqrt(Nr Nl) <m>_w = 1
    g = lambda nr: Ap * nr / np.sqrt(nl) * (ws * (1 - np.exp(-ms * Ac * nl / np.sqrt(nr) / 2))).sum() - np.log(2)
    lo, hi = 1e2, 1e6
    for _ in range(200):
        mid = np.sqrt(lo * hi); lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
    rows.append(dict(nlin=nl, mean_m=mw, w1=ws[ms == 1].sum(), nring_onset=on, nring_half=hi))
r = pd.DataFrame(rows)
# simulated f1 = 1/2 from the 200-run scan: interpolate mean_frac1 along N_ring at each N_lin
sim = []
for nl, g in t.groupby('nlin'):
    g = g.sort_values('nring'); x, y = g.nring.values, g.mean_frac1.values
    i = np.where((y[:-1] < 0.5) & (y[1:] >= 0.5))[0]
    sim.append(dict(nlin=nl, nring_sim=x[i[0]] + (0.5 - y[i[0]]) * (x[i[0]+1] - x[i[0]]) / (y[i[0]+1] - y[i[0]]) if len(i) else np.nan))
r = r.merge(pd.DataFrame(sim), on='nlin', how='left')
r['dev'] = r.nring_half / r.nring_sim - 1
pd.set_option('display.width', 200); print(r.round(3).to_string(index=False))
print('half vs sim: median |dev| %.3f, max |dev| %.3f over %d N_lin' % (r.dev.abs().median(), r.dev.abs().max(), r.dev.notna().sum()))
print('mean_m range %.2f-%.2f; onset N_ring range %.0f-%.0f; half N_ring min %.0f at N_lin %d; sim min %.0f at N_lin %d' % (
    r.mean_m.min(), r.mean_m.max(), r.nring_onset.min(), r.nring_onset.max(), r.nring_half.min(), r.nlin[r.nring_half.idxmin()],
    r.nring_sim.min(), r.nlin[r.nring_sim.idxmin()]))
# check: cyclised-cyclised term a sum l^2 / V = a N_lin <m>_w rho_lin; rho_lin = mlin nlin / L^3
t['cc'] = 0.20927677484111143 * t.nlin * t.mean_m * t.mlin * t.nlin / t.L ** 3
print('cyclised-cyclised mean neighbours: %.3f-%.3f' % (t.cc.min(), t.cc.max()))
# mass fraction of linear polymers in the ring mass
t['lin_frac'] = t.mlin * t.nlin / (t.mlin * t.nlin + t.mring * t.nring)
print('linear mass fraction: %.3f-%.3f' % (t.lin_frac.min(), t.lin_frac.max()))
r.to_csv('md_rates/gel_conditions_rouse_b2.csv', index=False)
