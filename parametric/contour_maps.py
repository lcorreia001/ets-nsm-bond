"""Maximum pull-out force on refined grids, for the contour plots of the paper. Usage: python contour_maps.py out.csv
map 1: theta x Lh, Li = 200 mm, d = 8, 10, 12 mm; map 2: theta x Li, Lh = 100 mm, d = 10 mm;
map 3: Li x Lh, d = 10 mm, with the lowest inclination that gives a depth of 50 mm and is not lower than 15 degrees."""
import math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'model'))
from ets_nsm import run, TANGENT
from laws import ets, nsm


def one(c):
    m, d, Lh, Li, t = c
    r = run(Lh, Li, t, d, 150e3, 2000, 25, nsm(25), ets(25), tangent=TANGENT*d)
    return dict(map=m, d_mm=d, Lh_mm=Lh, Li_mm=Li, theta_deg=round(t, 3), Fmax_kN=round(r['capacity']/1e3, 3), rupture_at_Fmax=r['mode'] == 'Rupture')


if __name__ == '__main__':
    L, T = np.arange(50, 301, 12.5), range(0, 91, 3)
    c = [(1, d, h, 200, t) for d in (8, 10, 12) for h in L for t in T] + [(2, 10, 100, i, t) for i in L for t in T]
    c += [(3, 10, h, i, max(15, math.degrees(math.asin(min(1, 50/i))))) for h in L for i in L]
    with Pool() as p:
        pd.DataFrame(p.map(one, c, chunksize=16)).to_csv(sys.argv[1], index=False)
    print(len(c), 'cases')
