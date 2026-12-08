#!/usr/bin/env python3
"""Stage-1 cyclised-ring lengths of a stage stopped at a fraction of the injected linear-polymer mass.

Input: one file of vis/stage1_dump_cycles.jl (nlin,mlin,trial,"l1 l2 ..."), lengths in closure order.
Each run keeps its rings in that order up to and including the one that brings the cyclised mass to
STOP x M_lin N_lin; the rest are discarded. Output: same format.
Usage: python3 truncate_cycles.py IN OUT [STOP=0.95]
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
stop = float(sys.argv[3]) if len(sys.argv) > 3 else 0.95
with open(src) as f, open(dst, 'w') as g:
    g.write(f.readline())
    for line in f:
        nlin, mlin, trial, lengths = line.rstrip('\n').split(',', 3)
        target = stop * int(nlin) * int(mlin)
        kept, mass = [], 0
        for tok in lengths.split():
            kept.append(tok)
            mass += int(tok)
            if mass >= target:
                break
        g.write(f'{nlin},{mlin},{trial},{" ".join(kept)}\n')
