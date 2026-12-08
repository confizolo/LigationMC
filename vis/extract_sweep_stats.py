#!/usr/bin/env python3
"""Per-system statistics straight from results_all.json (robust to garbled sweep_summary.csv rows).

For each system folder in SWEEP_DIR writes one row with, for the node and (if stored) mass definitions:
  n_trials, n_gelled, mean/std of the gelation stage, and mean/std of the largest-component fraction
  at gelation + k for k in OFFSETS (per trial, relative to that trial's own gelation stage).

Also, for the mass definition, mean/std of the elapsed time at gelation for every stored clock
(stage_times = all linears reacted; stage_times_50/80/90/95 = each stage ends when that share of the
linear mass has cyclised; recorded by runs from 2026-10-07 on).

Usage: python3 extract_sweep_stats.py SWEEP_DIR OUT_CSV
"""
import json
import os
import statistics as st
import sys

OFFSETS = (0, 1, 2, 3, 5)
TIME_KEYS = ('stage_times', 'stage_times_50', 'stage_times_80', 'stage_times_90', 'stage_times_95')


def stats(values):
    if not values:
        return float('nan'), float('nan')
    return st.mean(values), (st.stdev(values) if len(values) > 1 else 0.0)


def main(sweep_dir, out_csv):
    defs = [('node', 'largest_component_fraction', 'stages_to_half'),
            ('mass', 'largest_component_mass_fraction', 'stages_to_half_mass')]
    header = ['L', 'mring', 'nring', 'mlin', 'nlin', 'n_trials']
    for name, _, _ in defs:
        header += [f'n_gelled_{name}', f'mean_stage_{name}', f'std_stage_{name}']
        for k in OFFSETS:
            header += [f'mean_frac_{name}_gel+{k}', f'std_frac_{name}_gel+{k}']
    for tk in TIME_KEYS:
        header += [f'mean_time_gel_mass_{tk}', f'std_time_gel_mass_{tk}']
    rows = []
    for d in sorted(os.listdir(sweep_dir)):
        f = os.path.join(sweep_dir, d, 'results_all.json')
        if not d.startswith('L') or not os.path.exists(f):
            continue
        tag, trials = next(iter(json.load(open(f)).items()))
        parts = dict((p.rstrip('0123456789.'), p[len(p.rstrip('0123456789.')):]) for p in tag.split('_'))
        row = [parts['L'], parts['mring'], parts['nring'], parts['mlin'], parts['nlin'], len(trials)]
        for _, frac_key, stage_key in defs:
            if frac_key not in trials[0]:
                row += [''] * (3 + 2 * len(OFFSETS))
                continue
            gel = [t[stage_key] for t in trials if t[stage_key] is not None]
            row += [len(gel), *stats([float(g) for g in gel])]
            for k in OFFSETS:
                vals = [t[frac_key][t[stage_key] - 1 + k] for t in trials
                        if t[stage_key] is not None and t[stage_key] - 1 + k < len(t[frac_key])]
                row += [*stats(vals)]
        for tk in TIME_KEYS:
            vals = [t[tk][t['stages_to_half_mass'] - 1] for t in trials
                    if tk in t and t.get('stages_to_half_mass') is not None]
            row += [*stats(vals)]
        rows.append(row)
    with open(out_csv, 'w') as fh:
        fh.write(','.join(header) + '\n')
        for r in rows:
            fh.write(','.join(str(x) for x in r) + '\n')
    print(f'{len(rows)} systems -> {out_csv}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
