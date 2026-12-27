"""Influence of the ETS bond law. Writes data/D12_ets_bond_strength.csv:
set strength: tau_m and tau_f of the ETS law multiplied by 1, 0.75 and 0.70 (30 degrees, Li = 200 mm);
set slip: s_m = 0.215 mm and s_0 = 1.015 mm, the values of the NSM law, instead of 0.219 and 1.045 mm (216 cases with each pair).
Usage: python ets_bond_strength.py [out.csv]"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
P = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(P, '..', 'model'))
from ets_nsm import run, TANGENT
from laws import nsm, ets


def one(c):
    s, d, Lh, Li, t, b, factor, nsm_slips = c; law = np.array(ets(25, factor=factor))
    if nsm_slips: law[2:4] = nsm(25)[2:4]
    o = run(Lh, Li, t, d, 150e3, 2000, 25, nsm(25), law, tangent=TANGENT*d, beta=b)
    return (s, d, Lh, Li, t, b, factor, round(law[2], 4), round(law[3], 4), o['capacity']/1e3, o['mode'], o['n_bad'])


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(P, '..', 'data', 'D12_ets_bond_strength.csv'); D = (8., 10., 12.)
    c = [('strength', d, h, 200., 30., b, f, 0) for d in D for h in (50., 100., 200.) for b in (1., .6) for f in (1., .75, .7)]
    c += [('slip', d, h, i, t, b, 1., s) for d in D for h in (50., 100., 300.) for i in (100., 200., 300.) for t in (30., 45., 60., 90.) for b in (1., .6) for s in (0, 1)]
    with Pool() as p: x = p.map(one, c, chunksize=4)
    pd.DataFrame(x, columns='set d_mm Lh_mm Li_mm theta_deg beta factor_tau_m s_m_mm s_0_mm Fmax_kN failure_mode not_converged'.split()).round(4).to_csv(out, index=False)
