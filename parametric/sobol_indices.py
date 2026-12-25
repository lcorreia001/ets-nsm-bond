"""Sobol indices of the maximum pull-out force, with direct runs of the model (paper: N = 1024).
Usage: python sobol_indices.py N out.csv"""
import os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.stats import qmc
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'model'))
from ets_nsm import run
from laws import nsm, ets
F = [('d', 8, 12), ('lh', 50, 300), ('li', 100, 300), ('theta', 30, 90), ('Ef', 130, 170), ('ffu', 1500, 2500), ('fck', 16, 40), ('G_LT', 3, 5), ('alpha_h', .7, 1.3), ('alpha_i', .7, 1.3), ('tangent_d', 2, 4), ('beta', .6, 1)]
def one(x):
    d, lh, li, th, E, fu, fck, G, fh, fi, td, be = x
    r = run(lh, li, th, d, E*1e3, fu, fck, nsm(fck, factor=fh), ets(fck, factor=fi), G_LT=G*1e3, hmax=5., du=.02, tangent=td*d, beta=be)
    return r['capacity']/1e3, r['u_cap'], r['n_bad']
if __name__ == '__main__':
    N = int(sys.argv[1]); k = len(F); lo = np.array([f[1] for f in F], float); hi = np.array([f[2] for f in F], float)
    S = qmc.Sobol(2*k, seed=1).random(N); A = lo + S[:, :k]*(hi - lo); B = lo + S[:, k:]*(hi - lo)
    X = [A, B]
    for i in range(k): C = A.copy(); C[:, i] = B[:, i]; X.append(C)
    X = np.vstack(X); t = time.time()
    with Pool() as p: Y = np.array(p.map(one, X, chunksize=32))
    pd.DataFrame(np.c_[X, Y], columns=[f[0] for f in F] + ['Fmax_kN', 'sl_mm', 'n_bad']).to_csv(sys.argv[2], index=False, float_format='%.6g')
    print(len(X), 'runs', round(time.time() - t), 's; bad', Y[:, 2].sum())
    rng = np.random.default_rng(0)
    Y[:, :2] -= Y[:2*N, :2].mean(0)
    I = []
    for c, name in ((0, 'P'), (1, 'u')):
        y = Y[:, c].reshape(k + 2, N); a, b, ab = y[0], y[1], y[2:]
        def ind(j):
            m = np.r_[a[j], b[j]].mean(); v = np.r_[a[j], b[j]].var()
            return np.array([((b[j])*(ab[i][j] - a[j])).mean()/v for i in range(k)]), np.array([((a[j] - ab[i][j])**2).mean()/2/v for i in range(k)])
        s1, st = ind(np.arange(N)); bs = np.array([ind(rng.integers(0, N, N)) for _ in range(500)])
        q = np.percentile(bs, [2.5, 97.5], axis=0)
        print(name, 'mean %.2f sd %.2f sumS1 %.3f' % (a.mean(), a.std(), s1.sum()))
        I += [dict(out=name, factor=F[i][0], S1=s1[i], S1_lo=q[0, 0, i], S1_hi=q[1, 0, i], ST=st[i], ST_lo=q[0, 1, i], ST_hi=q[1, 1, i]) for i in range(k)]
        for i in range(k): print('%-6s S1 %.3f [%.3f, %.3f]  ST %.3f [%.3f, %.3f]' % (F[i][0], s1[i], q[0, 0, i], q[1, 0, i], st[i], q[0, 1, i], q[1, 1, i]))
    pd.DataFrame(I).round(4).to_csv(sys.argv[2].replace('.csv', '_indices.csv'), index=False)
