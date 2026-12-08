#!/usr/bin/env python3
"""Minimum of the stage-1 boundary (f1 = 1/2) of a fast-scan directory, as in plot_figure4_rouse.minimum: parabola in
log N_lin through the points within 3% of the lowest N_ring. Prints "NLIN NRING", N_lin rounded to the scan step (16)
and N_ring to 100. Usage: python3 vis/b2_optimum.py [sweep_stage1_boundary_rouse_b2]"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'paper_figures'))
os.chdir(os.path.join(HERE, '..', '..', 'paper_figures'))
from plot_si_figures import stage1_boundary_curve  # noqa: E402

d = sys.argv[1] if len(sys.argv) > 1 else 'sweep_stage1_boundary_rouse_b2'
b = stage1_boundary_curve(d)
b = b[(b[:, 0] >= 128) & (b[:, 0] <= 1024)]
sel = b[:, 1] < 1.03 * b[:, 1].min()
cf = np.polyfit(np.log(b[sel, 0]), b[sel, 1], 2)
xm = -cf[1] / (2 * cf[0])
nl, nr = np.exp(xm), np.polyval(cf, xm)
print(int(16 * round(nl / 16)), int(100 * round(nr / 100)))
