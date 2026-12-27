"""Maximum pull-out force for the contour plots of Section S10 (supplementary material). Usage: python contour_maps_supplement.py out.csv [n]
geometry: theta x Lh, for d = 8, 10, 12 mm and Li = 50 to 300 mm (Li = 200 mm is in D5_contour_maps.csv, map 1)
fck, ffu, Ef, alpha_h, alpha_i: theta x parameter, for d = 10 mm, Li = 200 mm and Lh = 50, 100, 200 mm. n: only n random cases."""
import os, random, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'model'))
from ets_nsm import run, TANGENT
from laws import ets, nsm

BASE = dict(d_mm=10, Lh_mm=100., Li_mm=200, theta_deg=0, Ef_GPa=150., ffu_MPa=2000., fck_MPa=25., alpha_h=1., alpha_i=1.)
RANGE = dict(fck_MPa=np.linspace(16, 50, 9), ffu_MPa=np.linspace(1250, 2750, 9), Ef_GPa=np.linspace(110, 190, 9),
             alpha_h=np.linspace(.6, 1.4, 9), alpha_i=np.linspace(.6, 1.4, 9))


def one(c):
    r = run(c['Lh_mm'], c['Li_mm'], c['theta_deg'], c['d_mm'], c['Ef_GPa']*1e3, c['ffu_MPa'], c['fck_MPa'],
            nsm(c['fck_MPa'], factor=c['alpha_h']), ets(c['fck_MPa'], factor=c['alpha_i']), tangent=TANGENT*c['d_mm'])
    return dict(c, Fmax_kN=round(r['capacity']/1e3, 3), rupture_at_Fmax=r['mode'] == 'Rupture', not_converged=r['n_bad'])


if __name__ == '__main__':
    T = range(0, 91, 3)
    c = [dict(BASE, map='geometry', d_mm=d, Lh_mm=h, Li_mm=i, theta_deg=t) for i in (50, 100, 150, 250, 300) for d in (8, 10, 12)
         for h in np.arange(50, 301, 12.5) for t in T]
    c += [dict(BASE, map=k, Lh_mm=h, theta_deg=t, **{k: float(x)}) for k, v in RANGE.items() for h in (50., 100., 200.) for x in v for t in T]
    if len(sys.argv) > 2:
        c = random.Random(1).sample(c, int(sys.argv[2]))
    t0 = time.time()
    with Pool() as p:
        d = pd.DataFrame(p.map(one, c, chunksize=16))
    d[['map'] + [x for x in d if x != 'map']].to_csv(sys.argv[1], index=False)
    print(len(c), 'cases in %.0f s, steps not converged: %d' % (time.time() - t0, d.not_converged.sum()))
