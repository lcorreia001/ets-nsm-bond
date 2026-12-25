"""Independent check of the finite element model: the differential equations of the two segments (Timoshenko beam) are solved by
collocation with scipy.integrate.solve_bvp, which uses the algorithm of MATLAB bvp4c (Kierzenka and Shampine 2001).
Usage: python bvp_check.py out.csv"""
import math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.integrate import solve_bvp
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, os.path.join(R, 'model'))
from ets_nsm import run, foundation
from laws import nsm, ets


def bond(s, L):
    a = np.abs(s); tm, sm, s0, tf = L[1:]
    return np.sign(s)*((tm - tf)*np.clip(np.minimum(a/sm, (s0 - a)/(s0 - sm)), 0, None) + tf*np.minimum(a/sm, 1))


def reaction(v, k, vm, va):
    a = np.abs(v)
    return np.sign(v)*k*np.where(a <= vm, a, np.where(a <= va, vm, vm*va/np.maximum(a, va)))


def n_seg(T):
    return 4 if T else 2


def solve(Lh, Li, theta, d, E, ffu, fck, lh, li, tangent=0., beta=1., G=4000., kappa=.9, tau_u=370., du=.01, tol=1e-5, umax=6.):
    """Segments: ETS, half of the transition with each law, NSM. With curvature k: u' = N/EA + k v, v' = r + V/KS - k u,
    N' = p tau + k V, V' = q - k N, so the curved bar is not replaced by straight elements."""
    A = math.pi*d*d/4; I = math.pi*d**4/64; EA, EI, KS, p = E*A, E*I, kappa*G*A, math.pi*d
    K = foundation(d, fck); t = math.radians(theta); T = tangent
    lim = np.array([ffu*A, tau_u*A, ffu*math.pi*d**3/32]); red = np.ones((n_seg(T), 3)); red[1:-1] = (beta, 1, beta)     # reduced strength in the transition
    La = (2*T if t == 0 else t*T/math.tan(t/2)); k = t/La if T else 0.
    parts = [(Li - T, li, 0.), (La/2, li, k), (La/2, lh, k), (Lh - T, lh, 0.)] if T else [(Li, li, 0.), (Lh, lh, 0.)]
    n = len(parts); c, s = (1., 0.) if T else (math.cos(t), math.sin(t))
    # per segment: u, N, v, rot, M, V ; xi in [0, 1]; forces scaled by S (N) and S*d (moment)
    S = lim[0]
    def seg(y, L, law, k):
        u, N, v, r, M, V = y; N, M, V = N*S, M*S*d, V*S
        return L*np.array([N/EA + k*v, (p*bond(u, law) + k*V)/S, r + V/KS - k*u, M/EI, -V/(S*d), (reaction(v, *K) - k*N)/S])
    f = lambda x, y: np.vstack([seg(y[6*i:6*i + 6], *q) for i, q in enumerate(parts)])
    x = np.linspace(0, 1, 81); y = np.zeros((6*n, 81)); U, F, UT = [0.], [0.], [0.]
    ub = du
    while ub < umax:
        def bc(a, b):
            z = [a[1], a[4], a[5], b[-6] - ub, b[-4], b[-3]]
            for j in range(n - 1):
                i, h = b[6*j:6*j + 6], a[6*j + 6:6*j + 12]
                z += [h[0] - c*i[0] + s*i[2], h[2] - s*i[0] - c*i[2], h[3] - i[3],
                      h[1] - c*i[1] + s*i[5], h[5] - s*i[1] - c*i[5], h[4] - i[4]]
            return np.array(z)
        r = solve_bvp(f, bc, x, y, tol=tol, max_nodes=20000)
        if not r.success: return U, F, UT, 'solver stopped at %.2f mm' % ub
        x, y = r.x, r.y
        if len(x) > 600: x = np.linspace(0, 1, 201); y = r.sol(x)
        z = r.sol(np.linspace(0, 1, 401)).reshape(n, 6, -1)[:, [1, 5, 4]]
        q = np.abs(z)*np.array([S, S, S*d])[None, :, None]/(lim*red)[:, :, None]
        U.append(ub); F.append(r.sol(1.)[-5]*S); UT.append(q.sum(1).max())
        if UT[-1] > 1 or F[-1] < .8*max(F): break
        ub += du
    return U, F, UT, ''


def one(a):
    Lh, Li, th, d, rt, beta = a; n, e = nsm(25), ets(25); g = (Lh, Li, th, d, 150e3, 2000, 25, n, e); k = dict(tangent=rt*d, beta=beta)
    U, F, UT, msg = solve(*g, **k); j = int(np.argmax(F)); C, uc, mode = F[j], U[j], 'debonding first'
    if UT[-1] > 1:
        w = (1 - UT[-2])/(UT[-1] - UT[-2]); Fr = F[-2] + w*(F[-1] - F[-2])
        j = int(np.argmax(F[:-1])); C, uc = F[j], U[j]
        if Fr >= C: C, uc, mode = Fr, U[-2] + w*(U[-1] - U[-2]), 'rupture'
    r = run(*g, du=.01, **k)
    return dict(d_mm=d, Lh_mm=Lh, Li_mm=Li, theta_deg=th, tangent_over_d=rt, beta=beta, Fmax_bvp_kN=C/1e3, Fmax_fe_kN=r['capacity']/1e3,
                diff_pct=100*(r['capacity']/C - 1), sl_bvp_mm=uc, sl_fe_mm=r['u_cap'], mode_bvp=mode, mode_fe=r['mode'], note=msg)


SHARP = [(100, 200, t, 10) for t in (0, 15, 30, 45, 60, 90)] + [(50, 200, t, 12) for t in (30, 60, 90)] + [(200, 200, 30, 12), (200, 200, 90, 8), (150, 100, 45, 8), (300, 300, 30, 10), (50, 50, 90, 8)]
CASES = [(*c, 0, 1.) for c in SHARP] + [(*c, 4, 1.) for c in SHARP[1:]] + [(*c, 4, .6) for c in SHARP[1:10]]
if __name__ == '__main__':
    with Pool(int(os.environ.get('NP', 4))) as p: D = pd.DataFrame(p.map(one, CASES, chunksize=1))
    D.round(4).to_csv(sys.argv[1], index=False); print(D.round(3).to_string())
