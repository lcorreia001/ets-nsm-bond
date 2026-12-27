"""Analyses with five strengths of the bend, beta = 0.6 to 1, not used in the fit of the simplified equation. Writes D11_bend_strength.csv:
set random: 200 random geometries and concrete strengths; near: 100 random geometries with Lh < 5d, with two meshes;
grid: 72 combinations with Lh = 50 and 100 mm, with two meshes; local: influence of the mesh for the case where the failure mode depends on it.
Usage: python bend_strength_checks.py [out.csv]"""
import math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
P = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(P, '..', 'model'))
from ets_nsm import run, TANGENT
from laws import nsm, ets
MESH = {'base': (2.5, 2., .005), 'fine': (1.25, 1., .0025), 'finest': (.625, .5, .0025)}   # straight segments, transition, slip increment [mm]
BETA = (.6, .7, .8, .9, 1.)
LOCAL = (.6, .7, .75, .78, .79, .8, .81, .82, .9, 1.)


def cases():
    r = np.random.default_rng(777); c = []
    for s, hi, n in (('random', (12, 300, 300, 90, 40), 200), ('near', (12, 60, 300, 60, 40), 100)):
        k = 0
        while k < n:
            x = r.uniform((8, 50, 100, 30, 16), hi)
            if x[2]*math.sin(math.radians(x[3])) < 50 or (s == 'near' and x[1] > 5*x[0]): continue
            c += [(s, *x, b, m) for b in BETA for m in (('base', 'fine') if s == 'near' else ('base',))]; k += 1
    c += [('grid', d, h, i, t, f, b, m) for d in (8., 10., 12.) for h in (50., 100.) for i in (200., 300.) for t in (30., 45.) for f in (16., 25., 40.) for b in BETA for m in ('base', 'fine')]
    return c + [('local', 12., 50., 300., 45., 40., b, m) for m in MESH for b in LOCAL]


def one(c):
    s, d, Lh, Li, t, f, b, m = c; hm, ha, du = MESH[m]
    o = run(Lh, Li, t, d, 150e3, 2000, f, nsm(f), ets(f), tangent=TANGENT*d, beta=b, hmax=hm, ha=ha, du=du)
    return (s, d, Lh, Li, t, f, b, hm, ha, du, o['capacity']/1e3, o['mode'], o['n_bad'])


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(P, '..', 'data', 'D11_bend_strength.csv')
    with Pool() as p: x = p.map(one, cases(), chunksize=4)
    pd.DataFrame(x, columns='set d_mm Lh_mm Li_mm theta_deg fck_MPa beta h_straight_mm h_transition_mm du_mm Fmax_kN failure_mode not_converged'.split()).round(5).to_csv(out, index=False)
