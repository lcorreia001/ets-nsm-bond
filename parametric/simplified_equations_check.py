"""Random cases for the simplified equations, with the transition of the paper. Writes data/D8_simplified_equations_check.csv:
500 cases used in the fits (set = fit) and 500 not used in any fit (set = check), for each beta.
Usage: python simplified_equations_check.py [--read]   (--read only compares the existing file with the equations)"""
import math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
P = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(P, '..', 'model'), P]
import laws
from ets_nsm import run, TANGENT
OUT = os.path.join(P, '..', 'data', 'D8_simplified_equations_check.csv')


def one(c):
    s, b, d, Lh, Li, t, f = c
    o = run(Lh, Li, t, d, 150e3, 2000, f, laws.nsm(f), laws.ets(f), umax=8., tangent=TANGENT*d, beta=b)
    return (*c, o['capacity']/1e3, o['mode'] == 'Rupture', o['n_bad'])


if __name__ == '__main__':
    if '--read' not in sys.argv:
        c = []
        for s, seed in (('fit', 20261224), ('check', 20261225)):
            r = np.random.default_rng(seed); k = 0
            while k < 500:
                d, Lh, Li, t, f = r.uniform(8, 12), r.uniform(50, 300), r.uniform(100, 300), r.uniform(30, 90), r.uniform(16, 40)
                if Li*math.sin(math.radians(t)) < 50: continue
                c += [(s, b, d, Lh, Li, t, f) for b in (1., .6)]; k += 1
        with Pool() as p:
            pd.DataFrame(p.map(one, c, chunksize=8), columns='set beta d_mm Lh_mm Li_mm theta_deg fck_MPa Fmax_kN rupture_at_Fmax not_converged'.split()).round(4).to_csv(OUT, index=False)
    from design_equations import simple, refined
    from common_equation import estimate
    x = pd.read_csv(OUT)
    for (s, b), y in x.groupby(['set', 'beta']):
        for n, e in (('Eq. (17)', estimate), ('Eq. (S17)', simple), ('Eq. (S18)', refined)):
            q = e(y.d_mm, y.Lh_mm, y.Li_mm, y.theta_deg, y.fck_MPa, b)/y.Fmax_kN
            print(f'{s:5s} beta {b}: {n} mean {q.mean():.3f}, CoV {q.std()/q.mean():.3f}, range {q.min():.2f} to {q.max():.2f}')
