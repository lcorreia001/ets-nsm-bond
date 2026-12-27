"""Simplified equation of the paper for the maximum pull-out force, Eqs. (17) to (19) (kN, mm, degrees, MPa).
One expression for all the strengths of the bend, beta between 0.60 and 1. Approximation to the numerical model, not validated with tests.
Range: d = 8 to 12 mm, Lh = 50 to 300 mm, Li = 100 to 300 mm with Li sin(theta) >= 50 mm, theta = 30 to 90 degrees, fck = 16 to 40 MPa,
deformed CFRP bars bonded with epoxy, groove of 2d, tangent length of 4d, Ef = 150 GPa, ffu = 2000 MPa.
Usage: python common_equation.py [--fit]   (comparison with the data files; --fit repeats the calibration of supplementary material, Section S11)"""
import os, sys
import numpy as np, pandas as pd

# adopted coefficients: h, a, l, u, p, q, m, r, s, t, w (Table S22 of the supplementary material)
COEF = (.54, 60., 10., .39, 34., 30., .90, 5.6, .90, .47, .88)
START = (.4, 60., 10., .3, 32., 31., .85, 4., 1.3, .25, .81)
GEOM = ['d_mm', 'Lh_mm', 'Li_mm', 'theta_deg', 'fck_MPa']
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')


def terms(d, Lh, Li, theta, fck, coef=COEF):
    """P0, Ph, Pj, Pc and Pr of Eq. (18) [kN]."""
    h, a, l, u, p, q, m, r, s, t, w = coef
    D, H, I, C, K = d/10, Lh/100, Li/100, (fck + 8)/33, fck/25
    z = np.tan(np.radians(theta)/2); X = C**.145/np.sqrt(D); lam = np.maximum(0, 5 - Lh/d)
    S = lambda x: np.sin(np.minimum(x, np.pi/2))
    return (7.24*D*H*C**.29, 60*D**1.5*C**.145*S(.68*X*(H + h*(1 - z))), D**1.5*C**u*(a + l*I - p*z/I)*S(w*X*(H + I)),
            q*D**2*K**m/z + r*D, 50*np.pi*D**2/(1 + s*z + t*lam**2))


def estimate(d, Lh, Li, theta, fck=25., beta=1., coef=COEF):
    """Maximum pull-out force [kN], Eq. (17)."""
    P0, Ph, Pj, Pc, Pr = terms(d, Lh, Li, theta, fck, coef)
    return P0 + np.maximum(Ph, np.minimum(np.minimum(Pj, Pc), beta*Pr))


def read():
    """Parametric study, random cases used in the fit and random cases kept for the check."""
    g = []
    for f, b in (('D1_parametric_geometry.csv', 1.), ('D1b_parametric_geometry_beta060.csv', .6)):
        x = pd.read_csv(os.path.join(DATA, f)); g.append(x[(~x.depth_below_50mm) & (x.theta_deg >= 30) & (x.Li_mm >= 100)].assign(beta=b))
    e = pd.read_csv(os.path.join(DATA, 'D8_simplified_equations_check.csv'))
    return pd.concat(g, ignore_index=True), e[e['set'] == 'fit'], e[e['set'] == 'check']


def fit(g, e):
    """Least squares of ln(F), with the same total weight for the parametric study and for the random cases."""
    from scipy.optimize import least_squares
    x = pd.concat([g, e], ignore_index=True); v = [x[k].to_numpy(float) for k in GEOM + ['beta']]; F = x.Fmax_kN.to_numpy()
    w = np.r_[np.full(len(g), np.sqrt(len(e)/len(g))), np.ones(len(e))]
    return least_squares(lambda c: w*np.log(np.maximum(1, estimate(*v, coef=c))/F), START, ftol=1e-9).x


def report(name, x):
    for b, y in x.groupby('beta'):
        q = estimate(*[y[k].to_numpy(float) for k in GEOM], b)/y.Fmax_kN; e = 100*(q - 1).abs()
        print(f'{name:28s} beta {b:.2f}: n = {len(y):5d}, mean {q.mean():.3f}, CoV {100*q.std()/q.mean():.2f}%, range {q.min():.3f} to {q.max():.3f}, mean error {e.mean():.2f}%, 95% of the errors below {e.quantile(.95):.2f}%')


if __name__ == '__main__':
    g, e, c = read()
    if '--fit' in sys.argv: print('fitted ', np.round(fit(g, e), 3)); print('adopted', np.array(COEF))
    report('D1, D1b (fit)', g); report('D8 fit', e); report('D8 check', c)
    x = pd.read_csv(os.path.join(DATA, 'D11_bend_strength.csv'))
    for s in ('random', 'near', 'grid'): report('D11 ' + s, x[(x['set'] == s) & (x.h_straight_mm == 2.5)])
