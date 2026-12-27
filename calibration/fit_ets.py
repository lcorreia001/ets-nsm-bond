"""Fit of the ETS bond strength (one level per study, factors for bar and adhesive) to data/B_ets_tests.csv.
Usage: python fit_ets.py [--loso]"""
import os, sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from pullout import peaks

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
S_M, ETA, FRICTION = 0.219, 4.77, 0.15            # shape taken from the NSM law, see the paper
COV = ['Steel', 'GFRP', 'AFRP', 'other adhesive']


def predict(level, factors, t, **num):
    X = np.column_stack([(t.fibre == f).values for f in COV[:3]] + [(t.adhesive != 'epoxy').values]).astype(float)
    tm = np.exp(level + 0.5*np.log(t.fc_cylinder_MPa.values/30) + X@factors)
    return peaks(t.Lb_mm.values, t.d_mm.values, t.Ef_GPa.values*1e3, tm, S_M, ETA*S_M, FRICTION*tm, **num)[0]/1e3


def fit(t, **num):
    st = sorted(t.study.unique())
    j = t.study.map({s: i for i, s in enumerate(st)}).values
    f = lambda x: np.log(predict(x[:len(st)][j], x[len(st):], t, **num)/t.Fmax_exp_kN.values)
    return least_squares(f, np.r_[np.full(len(st), np.log(15)), np.zeros(4)], diff_step=0.02), st


if __name__ == '__main__':
    t = pd.read_csv(os.path.join(DATA, 'B_ets_tests.csv'))
    cal, held_out = t[t.role == 'calibration'], t[t.role == 'held-out']
    r, st = fit(cal)
    L, f = r.x[:len(st)], r.x[len(st):]
    print('study levels of tau_m [MPa]:', {s: round(float(np.exp(v)), 1) for s, v in zip(st, L)})
    print(f'mean level: {np.exp(L.mean()):.2f} MPa; factors:', {n: round(float(np.exp(v)), 3) for n, v in zip(COV, f)})
    for n, g in (('calibration', cal), ('held-out', held_out)):
        q = predict(L.mean(), f, g)/g.Fmax_exp_kN.values
        print(f'{n} at the mean level: n = {len(q)}, mean = {q.mean():.3f}, CoV = {q.std(ddof=1)/q.mean():.3f}')
    if '--loso' in sys.argv:
        q = []
        for s in st:
            x, o = fit(cal[cal.study != s], n=100, n_slip=150)
            g = cal[cal.study == s]
            q.append(predict(x.x[:len(o)].mean(), x.x[len(o):], g)/g.Fmax_exp_kN.values)
        print('leave-one-study-out rms ln = %.3f' % np.sqrt((np.log(np.concatenate(q))**2).mean()))
