#!/usr/bin/env python3
"""Per-system statistics (same columns as eddie_mass_k2_0177/stats_L800ext.csv, mass-based gel definition) from the
per-trial results_all.json of a full-MC sweep directory, e.g. 6_LigMC/sweep_L800_rouse or sweep_row_plus10_rouse.
Gelation stage = stages_to_half_mass (largest component >= 1/2 of the mass); gel+k = largest-component mass fraction
k stages after gelation. Unfinished systems (no results_all.json yet) are skipped.
Usage: python build_mc_stats.py SWEEP_DIR OUT_CSV"""
import glob, json, os, sys
import numpy as np, pandas as pd

ROOT6 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def system_row(f):
    tag, trials = next(iter(json.load(open(f)).items()))
    L = float(tag.split('_')[0][1:])
    num = lambda k: int(next(x for x in tag.split('_') if x.startswith(k))[len(k):])
    row = dict(L=L, mring=num('mring'), nring=num('nring'), mlin=num('mlin'), nlin=num('nlin'), n_trials=len(trials))
    stg = np.array([t['stages_to_half_mass'] or 0 for t in trials])
    ok = stg > 0
    row['n_gelled_mass'] = int(ok.sum())
    row['mean_stage_mass'] = stg[ok].mean() if ok.any() else np.nan
    row['std_stage_mass'] = stg[ok].std() if ok.any() else np.nan
    for k in (0, 1, 2, 3, 5):
        v = [t['largest_component_mass_fraction'][s - 1 + k] for t, s in zip(trials, stg)
             if s and s - 1 + k < len(t['largest_component_mass_fraction'])]
        row[f'mean_frac_mass_gel+{k}'] = np.mean(v) if v else np.nan
        row[f'std_frac_mass_gel+{k}'] = np.std(v) if v else np.nan
    for q in ('', '_50', '_90', '_95'):           # duration of the stage at which the system gels
        v = [t[f'stage_times{q}'][s - 1] for t, s in zip(trials, stg) if s]
        row[f'mean_time_gel_mass_stage_times{q}'] = np.mean(v) if v else np.nan
    return row


def main():
    src, out = sys.argv[1], sys.argv[2]
    fs = glob.glob(os.path.join(ROOT6, src, '**', 'results_all.json'), recursive=True)
    d = pd.DataFrame([system_row(f) for f in fs]).sort_values(['nring', 'nlin'])
    d.to_csv(out, index=False)
    print(f'{len(d)} systems, N_ring {d.nring.min()}-{d.nring.max()} ({d.nring.nunique()} rows) -> {out}')


if __name__ == '__main__':
    main()
