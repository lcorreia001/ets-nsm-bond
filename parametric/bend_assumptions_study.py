"""Table and data of the section on the assumptions at the bend. Writes data/D9_bend_assumptions.csv.
Usage: python bend_assumptions_study.py [--table]   (--table only prints the comparison for d = 10 mm)
The transition is defined by its tangent length T (r = T/tan(theta/2)) or by a constant radius r. beta = factor on the strength of the
bend. The reference of the paper is T = 4d."""
import math, os, sys
from multiprocessing import Pool
import pandas as pd
P = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(P, '..', 'model'), os.path.join(P, '..', 'calibration')]
import ets_nsm, laws
from bend_assumptions import run, new_law, foundation
from pullout import peaks

H, I = laws.nsm(25), laws.ets(25)
BENDS = {'sharp': (0, 0), 'T=2d': (2, 0), 'T=3d': (3, 0), 'T=4d': (4, 0), 'r=5d': (0, 5), 'r=10d': (0, 10), 'r=16d': (0, 16)}
COLUMNS = ((50, 15), (50, 30), (50, 60), (100, 30), (200, 30))


def straight(L, d, law):
    return peaks([L], [d], [150e3], [law[1]], [law[2]], [law[3]], [law[4]])[0][0]/1e3


def tangent(b, t, d):
    T, r = BENDS[b]
    return T*d + r*d*math.tan(math.radians(t/2))


def fits(T, lh, li=200):
    """The transition is considered if it is shorter than both segments"""
    return T <= min(lh, li) + 1e-9


def k(**a): return foundation(10., 25, **a)
def e(f=1., eta=I[3]/I[2], rf=.15): return new_law(f*I[1], I[2], eta, rf)
def n(rf): return new_law(H[1], H[2], H[3]/H[2], rf)


CASES = {**{b: dict(bend=b) for b in ('T=4d', 'sharp', 'T=2d', 'T=3d', 'r=5d', 'r=10d', 'r=16d')},
         'NSM law in the transition': dict(bend_law='nsm'), 'ETS law in the transition': dict(bend_law='ets'),
         'tau_u=200': dict(tau_u=200.), '(N+M)^2+V^2': dict(rule=1), 'kf x0.5': dict(kf=k(cf=.5)), 'kf x2': dict(kf=k(cf=2.)),
         'plateau 1.5fck': dict(kf=k(pf=1.5)), 'plateau fck': dict(kf=k(pf=1.)), 'no softening': dict(kf=k(va=1e4)),
         'free rotation': dict(free=True), 'friction 0.05': dict(law_h=n(.05), law_i=e(rf=.05)),
         'friction 0.45': dict(law_h=n(.45), law_i=e(rf=.45)), 'ETS x0.75': dict(law_i=e(.75)), 'ETS x1.45': dict(law_i=e(1.45)),
         'ETS s0 x0.5': dict(law_i=e(eta=I[3]/I[2]/2)), 'ETS s0 x2': dict(law_i=e(eta=I[3]/I[2]*2))}


def row(name):
    a = {**dict(law_h=H, law_i=I, umax=5., drop=.25), **CASES[name]}; b = a.pop('bend', 'T=4d'); o = []; rev = 0
    for lh, t in COLUMNS:
        T = tangent(b, t, 10.)
        for be in (1., .6):
            if not fits(T, lh): o.append('  --'); continue
            r = run(lh, 200, t, tangent=T, beta=be, **a); rev = max(rev, r['rev'])
            o.append(f"{r['F']/straight(lh, 10., a['law_h']):4.2f}" + ('R' if r['mode'] == 'rup' else ' '))
    return f'{name:26s}' + '  '.join(f'{x}/{y}' for x, y in zip(o[::2], o[1::2])) + f'   reversal {rev:.3f} mm'


def one(c):
    d, b, beta, lh, t = c; T = tangent(b, t, d)
    o = ets_nsm.run(lh, 200, t, d, 150e3, 2000, 25, H, I, tangent=T, beta=beta, umax=8.); F0 = straight(lh, d, H)
    return (int(d), lh, 200, t, b, round(T/d, 3), round(T/d/math.tan(math.radians(t/2)), 2), beta, round(o['capacity']/1e3, 3), round(F0, 3),
            round(o['capacity']/1e3/F0, 4), 'Rupture' if o['mode'] == 'Rupture' else 'Debonding', o['n_bad'])


if __name__ == '__main__':
    with Pool() as p:
        if '--table' in sys.argv:
            print(f'{"beta = 1 / 0.6":26s}' + '  '.join(f'{lh:4d} mm {t:2d} deg' for lh, t in COLUMNS), *p.map(row, CASES, chunksize=1), sep='\n')
        else:
            c = [(d, b, be, lh, t) for d in (8., 10., 12.) for b in BENDS for be in (1., .8, .6, .45) for lh in (50, 100, 200)
                 for t in (range(15, 91, 5) if d == 10 else (15, 30, 45, 60, 90)) if fits(tangent(b, t, d), lh)]
            pd.DataFrame(p.map(one, c, chunksize=8), columns='d_mm Lh_mm Li_mm theta_deg bend tangent_over_d r_over_d beta Fmax_kN F_straight_kN ratio_to_straight failure_at_Fmax not_converged'.split()
                         ).to_csv(os.path.join(P, '..', 'data', 'D9_bend_assumptions.csv'), index=False)
