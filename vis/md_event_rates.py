#!/usr/bin/env python3
"""Reconstruct every ligation event (merge / closure) of MD ligation stages from the LAMMPS bond dumps (read-only on cmstore).

Bond dumps are written every 1e5 steps (1000 tau). New bonds = bonds present at the end of the stage but not at its
start; the dump in which each first appears is found by bisection. Events in the same window are replayed with a
union-find (a bond joining two ends of one chain is a closure). Event time = window midpoint, measured from the
first dump of the stage (many runs start at step 2e7).
The reactive precursors of ligation stage k are the last M_l*N_lin atoms (rings first, then the precursors of stages
0..k in order); every new bond is checked to join two ends of these precursors.

Output: md_rates/md_events_stage0.csv for stage 0, md_rates/md_events_stages<K1>-<K2>.csv otherwise
        (nring,nlin,mlin,rep,stage,t,kind,li,lj)  lengths in beads before the event.
Usage: python md_event_rates.py [NPROC] [K | K1-K2]   (default stage 0)
"""
import glob, os, re, sys
from multiprocessing import Pool
import numpy as np, pandas as pd

MD = os.environ.get('MD_ROOT', '/storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels') + '/L80'
OUT_DIR = os.path.join(os.path.dirname(__file__), '..', 'md_rates')
SYSTEMS = [(nr, ml, nl) for nr in (256, 512, 768, 1024) for ml, nl in ((6, 64), (3, 96), (2, 128), (1, 160))]
DT = 0.01


def read_linear_bonds(path, first_lin):
    d = pd.read_csv(path, skiprows=9, sep=r'\s+', header=None, usecols=[1, 2]).to_numpy()
    d = d[(d[:, 0] >= first_lin) | (d[:, 1] >= first_lin)]
    return {(min(a, b), max(a, b)) for a, b in d}


def run_events(args):
    nr, ml, nl, stage_dir, k = args
    files = glob.glob(os.path.join(stage_dir, 'dumps', '*.bonds'))
    steps = sorted(int(re.search(r'\.(\d+)\.bonds$', f).group(1)) for f in files)
    if len(steps) < 2:
        return []
    path = lambda s: os.path.join(stage_dir, 'dumps', f'melt-ligation.{s}.bonds')
    with open(path(steps[0])) as fh:
        for _ in range(3): fh.readline()
        nbonds0 = int(fh.readline())
    mr = int(re.search(r'/mr(\d+)/', stage_dir).group(1))
    if (k == 0 and nbonds0 != mr * nr + ml * (nl - 1)) or nbonds0 < mr * nr + (k + 1) * ml * (nl - 1):
        return [('BAD_LAYOUT', stage_dir)]
    first_lin = mr * nr + k * ml * nl + 1      # first atom of this stage's precursors
    cache = {}
    def bonds(i):
        if i not in cache:
            cache[i] = read_linear_bonds(path(steps[i]), first_lin)
        return cache[i]
    new = bonds(len(steps) - 1) - bonds(0)
    # first dump index containing each new bond (bisection)
    appear = {}
    for b in new:
        lo, hi = 0, len(steps) - 1          # absent at lo, present at hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if b in bonds(mid): hi = mid
            else: lo = mid
        appear[b] = hi
    # replay
    chain_of = lambda a: (a - first_lin) // nl
    parent = list(range(ml)); length = [nl] * ml
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    rows = []
    for b, i in sorted(appear.items(), key=lambda kv: kv[1]):
        a1, a2 = b
        for a in b:
            if a < first_lin or (a - first_lin) % nl not in (0, nl - 1):
                return [('NOT_END', stage_dir)]
        t = (0.5 * (steps[i - 1] + steps[i]) - steps[0]) * DT   # time since the start of the stage
        c1, c2 = find(chain_of(a1)), find(chain_of(a2))
        if c1 == c2:
            rows.append((nr, nl, ml, stage_dir, k, t, 'close', length[c1], 0))
        else:
            rows.append((nr, nl, ml, stage_dir, k, t, 'merge', length[c1], length[c2]))
            parent[c2] = c1; length[c1] += length[c2]
    rows.append((nr, nl, ml, stage_dir, k, (steps[-1] - steps[0]) * DT, 'end', 0, 0))
    return rows


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    st = sys.argv[2] if len(sys.argv) > 2 else '0'
    k1, k2 = (int(x) for x in st.split('-')) if '-' in st else (int(st), int(st))
    out = os.path.join(OUT_DIR, 'md_events_stage0.csv' if (k1, k2) == (0, 0) else f'md_events_stages{k1}-{k2}.csv')
    tasks = []
    for nr, ml, nl in SYSTEMS:
        for k in range(k1, k2 + 1):
            for d in sorted(glob.glob(f'{MD}/mr*/nr{nr}/ml{ml}/nl{nl}/rep*/ligation{k}')):
                tasks.append((nr, ml, nl, d, k))
    print(len(tasks), 'runs', flush=True)
    with Pool(nproc) as p:
        res = p.map(run_events, tasks, chunksize=4)
    bad = [r for rr in res for r in rr if r[0] in ('BAD_LAYOUT', 'NOT_END')]
    print('bad runs:', len(bad), bad[:5])
    rows = [r for rr in res for r in rr if r[0] not in ('BAD_LAYOUT', 'NOT_END')]
    df = pd.DataFrame(rows, columns=['nring', 'nlin', 'mlin', 'run', 'stage', 't', 'kind', 'li', 'lj'])
    df['rep'] = df.run.str.extract(r'/rep(\d+)/').astype(int)
    df.drop(columns='run').to_csv(out, index=False)
    print(df.groupby(['nring', 'nlin']).kind.value_counts().unstack().to_string())


if __name__ == '__main__':
    main()
