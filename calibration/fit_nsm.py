"""Fit of the NSM bond law (nine coefficients) to data/A_nsm_tests.csv, and its check on the held-out studies.
Usage: python fit_nsm.py          coefficients and predictions
       python fit_nsm.py --loso   adds the leave-one-study-out validation"""
import os, sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from pullout import peaks

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
NAMES = ['a_0', 'a_fc', 'a_D', 'a_C', 'a_k', 'e_0', 'e_D', 'c_0', 'c_D']
START = np.array([np.log(12), 0, 0.1, -1.1, 0, np.log(4), 0, np.log(0.3), -0.3])
SD_F, SD_S, FRICTION = 0.12, 0.35, 0.15


def predict(x, t, **num):
    p = dict(zip(NAMES, x))
    D, C = t.D.values, (t.adhesive == 'cementitious').values*1.0
    tm = np.exp(p['a_0'] + p['a_fc']*np.log(t.fc_cylinder_MPa.values/30) + p['a_D']*D + p['a_C']*C
                + p['a_k']*np.log(t.groove_width_mm.values/t.d_mm.values/2))
    sm = np.exp(p['c_0'] + p['c_D']*D)
    eta = 1.2 + np.exp(p['e_0'] + p['e_D']*D)
    F, s = peaks(t.Lb_mm.values, t.d_mm.values, t.Ef_GPa.values*1e3, tm, sm, eta*sm, FRICTION*tm, **num)
    return F/1e3, s


def residuals(x, t, num):
    F, s = predict(x, t, **num)
    m = t.sl_exp_mm.notna().values
    return np.r_[np.log(F/t.Fmax_exp_kN.values)/SD_F, np.log(np.maximum(s[m], 1e-4)/t.sl_exp_mm.values[m])/SD_S]


def fit(t, x0=START, **num):
    return least_squares(residuals, x0, args=(t, num), diff_step=0.02, max_nfev=200)


def report(label, q):
    print(f'{label}: n = {len(q)}, mean = {q.mean():.3f}, CoV = {q.std()/q.mean():.3f}, sd ln = {np.log(q).std():.3f}')


if __name__ == '__main__':
    t = pd.read_csv(os.path.join(DATA, 'A_nsm_tests.csv'))
    cal = t[t.role == 'calibration']
    coarse = fit(cal, n=100, n_slip=150)
    r = fit(cal, coarse.x)
    cov = np.linalg.inv(r.jac.T@r.jac)*2*r.cost/(len(r.fun) - len(r.x))
    for n, v, e in zip(NAMES, r.x, np.sqrt(np.diag(cov))):
        print(f'{n:5s} {v:8.4f}  (standard error {e:.3f})')
    for (role, adh), g in t.groupby(['role', 'adhesive']):
        report(f'{role}, {adh}', predict(r.x, g)[0]/g.Fmax_exp_kN.values)
    if '--loso' in sys.argv:
        q = []
        for s in cal.study.unique():
            x = fit(cal[cal.study != s], r.x, n=100, n_slip=150).x
            g = cal[cal.study == s]
            q.append(predict(x, g)[0]/g.Fmax_exp_kN.values)
            print(f'  without {s}: mean of the study left out = {q[-1].mean():.2f}')
        report('leave-one-study-out', np.concatenate(q))
