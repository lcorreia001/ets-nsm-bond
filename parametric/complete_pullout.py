"""Inclined bars that debond with no rupture up to 15 mm of slip, analysed up to a slip of Lh + Li (supplementary material, Section S8.2).
Usage: python complete_pullout.py out.csv [number of cases, default all]"""
import os, sys
from multiprocessing import Pool
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'model'))
from ets_nsm import run, TANGENT
from laws import ets, nsm

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
KEYS = ['study', 'd_mm', 'Lh_mm', 'Li_mm', 'theta_deg', 'Ef_GPa', 'ffu_MPa', 'fck_MPa', 'G_LT_GPa', 'alpha_h', 'alpha_i', 'Fmax_kN']
DU = 0.1


def one(c):
    r = run(c['Lh_mm'], c['Li_mm'], c['theta_deg'], c['d_mm'], c['Ef_GPa']*1e3, c['ffu_MPa'], c['fck_MPa'],
            nsm(c['fck_MPa'], factor=c['alpha_h']), ets(c['fck_MPa'], factor=c['alpha_i']), du=DU, drop=2.0,
            G_LT=None if pd.isna(c['G_LT_GPa']) else c['G_LT_GPa']*1e3, umax=float(c['Lh_mm'] + c['Li_mm']), tangent=TANGENT*c['d_mm'])
    k = round(15/DU)
    return dict(c, sl_at_rupture_mm=r['u_rup'], F_after_15mm_kN=round(max(r['P'][k:])/1e3, 3), not_converged=r['n_bad'])


if __name__ == '__main__':
    d = pd.read_csv(os.path.join(DATA, 'D1_parametric_geometry.csv')).assign(study='geometry')      # beta = 1
    d = d[(d.failure_mode == 'Debonding') & (d.theta_deg > 0)][KEYS]
    if len(sys.argv) > 2:
        d = d.sample(int(sys.argv[2]), random_state=1)
    with Pool() as p:
        o = pd.DataFrame(p.map(one, d.to_dict('records'), chunksize=8))
    o.to_csv(sys.argv[1], index=False)
    print(len(o), 'cases,', o.sl_at_rupture_mm.notna().sum(), 'ruptured; highest force after 15 mm / Fmax = %.3f' % (o.F_after_15mm_kN/o.Fmax_kN).max())
