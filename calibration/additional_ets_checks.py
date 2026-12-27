"""Bond law of the ETS bars, without refitting, against tests that were not used in the derivation (supplementary material, Section S6.3):
data/B2_ets_additional_tests.csv: tests that became eligible after the derivation of the law;
data/B3_square_bars_COR23.csv: pull-out tests on straight square CFRP bars bonded in holes (COR23).
Usage: python additional_ets_checks.py"""
import math, os
import numpy as np, pandas as pd
from fit_ets import DATA, S_M, ETA, FRICTION, predict
from pullout import peaks

LEVEL, FACTORS = 2.760, np.log([0.872, 0.856, 0.453, 0.649])      # Steel, GFRP, AFRP, other adhesive


def square(t):
    """Square bar of side a: the circle of diameter a has the same ratio perimeter/area; the force is scaled by the area."""
    tm = np.exp(LEVEL + 0.5*np.log(t.fc_cylinder_MPa.values/30))
    return peaks(t.Lb_mm.values, t.side_mm.values, t.Ef_GPa.values*1e3, tm, S_M, ETA*S_M, FRICTION*tm)[0]/1e3*4/math.pi


def line(name, q):
    cov = f'{q.std(ddof=1)/q.mean():.0%}' if len(q) > 1 else '--'
    print(f'{name:28s} n = {len(q):2d}, mean = {q.mean():.2f}, CoV = {cov}, mean absolute error = {np.abs(q - 1).mean():.0%}')


if __name__ == '__main__':
    t = pd.read_csv(os.path.join(DATA, 'B2_ets_additional_tests.csv'))
    q = predict(LEVEL, FACTORS, t)/t.Fmax_exp_kN.values
    for s in ('DAL13', 'MUT26', 'WAN24'):
        line(s, q[(t.study == s).values])
    line('all', q)
    t = pd.read_csv(os.path.join(DATA, 'B3_square_bars_COR23.csv'))
    F = square(t)
    for L in (100, 200, 300):
        m = (t.Lb_mm == L).values
        print(f'Lb = {L} mm: predicted {F[m][0]:.1f} kN, mean of the tests {t.Fmax_exp_kN[m].mean():.1f} kN')
        line(f'COR23, Lb = {L} mm', F[m]/t.Fmax_exp_kN.values[m])
    line('COR23, all', F/t.Fmax_exp_kN.values)
