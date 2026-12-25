"""Parametric study of the paper.
Usage: python run_campaign.py geometry|material out.csv [step of theta, default 1] [tangent length/d, default 4; 0 = sharp bend]
       [beta, factor on the strength of the bar, default 1] [G_LT in GPa, geometry only, default 4; 0 = no shear deformation]"""
import math, os, sys
from multiprocessing import Pool
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'model'))
from ets_nsm import run, TANGENT
from laws import ets, nsm

BASE = dict(Lh=100, Li=200, d=10, Ef=150, ffu=2000, fck=25, G_LT=4, alpha_h=1.0, alpha_i=1.0)


def one(c):
    a = (c['Lh'], c['Li'], c['theta'], c['d'], c['Ef']*1e3, c['ffu'], c['fck'],
         nsm(c['fck'], factor=c['alpha_h']), ets(c['fck'], factor=c['alpha_i']))
    G = None if c['G_LT'] is None else c['G_LT']*1e3
    k = dict(G_LT=G, tangent=c['tangent_over_d']*c['d'], beta=c['beta'])
    r = run(*a, du=0.005, **k)
    # failure mode: the analysis goes on after the 20% load drop, up to rupture or 15 mm of slip
    q = r if r['u_rup'] else run(*a, du=0.02, drop=2.0, **k)
    if r['u_rup']:
        mode = r['mode']
    else:
        mode = 'Debonding then rupture' if q['u_rup'] else 'Debonding'
    kN = lambda x: None if x is None else round(x/1e3, 3)
    return dict(Fmax_kN=kN(r['capacity']), sl_at_Fmax_mm=round(r['u_cap'], 4), **c, failure_mode=mode,
                rupture_before_20pct_drop=r['u_rup'] is not None, F_bend_kN=kN(r['sec'][3]), F_bend_ETS_side_kN=kN(r['sec'][4]), critical_section=place(r), F_rupture_kN=kN(q['P_rup']),
                sl_at_rupture_mm=q['u_rup'], depth_below_50mm=c['Li']*math.sin(math.radians(c['theta'])) < 50 - 1e-9,
                N_Nu=round(r['sec'][0], 4), V_Vu=round(r['sec'][1], 4), M_Mu=round(r['sec'][2], 4), not_converged=r['n_bad'] + q['n_bad'])


def place(r):
    a, b = r['x_bend']; x = r['x_crit']
    return 'bend' if a - 1e-6 <= x <= b + 1e-6 else 'ETS' if x < a else 'NSM' if x < r['length'] - 1e-6 else 'loaded end'


def cases(study, step):
    ang, L = range(0, 91, step), range(50, 301, 50)
    if study == 'geometry':
        return [dict(BASE, Lh=h, Li=i, d=d, theta=t) for d in (8, 10, 12) for h in L for i in L for t in ang]
    m = [{}] + [dict(Ef=x) for x in (130, 170)] + [dict(ffu=x) for x in (1500, 2500)] + [dict(fck=x) for x in (16, 40)]
    m += [dict(G_LT=x) for x in (3, 5, None)]
    m += [dict(alpha_h=a, alpha_i=b) for a in (.7, 1., 1.3) for b in (.7, 1., 1.3) if (a, b) != (1., 1.)]
    return [dict(BASE, theta=t, **x) for x in m for t in ang]


if __name__ == '__main__':
    v = [float(x) for x in sys.argv[3:]] + [1, TANGENT, 1, 4][len(sys.argv) - 3:]
    c = [dict(x, tangent_over_d=v[1], beta=v[2]) for x in cases(sys.argv[1], int(v[0]))]
    if sys.argv[1] == 'geometry':
        c = [dict(x, G_LT=v[3] or None) for x in c]
    with Pool() as p:
        pd.DataFrame(p.map(one, c, chunksize=16)).rename(columns=dict(Lh='Lh_mm', Li='Li_mm', d='d_mm', theta='theta_deg', Ef='Ef_GPa', ffu='ffu_MPa', fck='fck_MPa', G_LT='G_LT_GPa')).to_csv(sys.argv[2], index=False)
    print(len(c), 'cases')
