"""Independent regressions for beta = 1 and 0.6 (supplementary material, Section S11.2; kN, mm, degrees, MPa) and their comparison with the parametric study.
The equation adopted in the paper is in common_equation.py.
Bars with the transition of the paper (tangent length of 4d); beta = factor on the strength of the bend, 1 or 0.6.
Range: d = 8 to 12 mm, Lh = 50 to 300 mm, Li = 100 to 300 mm with Li sin(theta) >= 50 mm, theta = 30 to 90 degrees, fck = 16 to 40 MPa."""
import os
import numpy as np, pandas as pd

SIMPLE = {1.0: (1.090, 1.416, 0.238, 0.391), 0.6: (0.859, 1.455, 0.251, 0.304)}      # Eq. (S17)
REFINED = {1.0: (280., 4.0, 0.46), 0.6: (150., 2.5, 0.28)}                             # Eqs. (S18) and (S19)


def simple(d, Lh, Li, theta, fck=25, beta=1.0):
    c, a, b, n = SIMPLE[beta]
    return c*d**a*Lh**b*(theta/30)**-n


def refined(d, Lh, Li, theta, fck=25, beta=1.0):
    L45, n, m = REFINED[beta]
    Lie = np.minimum(Li, L45*(d/10)**2*(45/theta)**n)            # effective length of the ETS segment
    return 0.375*d**1.25*(Lh + Lie)**0.43*((fck + 8)/33)**m


if __name__ == '__main__':
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
    for beta, f in ((1.0, 'D1_parametric_geometry.csv'), (0.6, 'D1b_parametric_geometry_beta060.csv')):
        g = pd.read_csv(os.path.join(D, f)); g = g[(~g.depth_below_50mm) & (g.theta_deg >= 30) & (g.Li_mm >= 100)]
        for n, e in (('Eq. (S17)', simple), ('Eq. (S18)', refined)):
            q = e(g.d_mm, g.Lh_mm, g.Li_mm, g.theta_deg, 25, beta)/g.Fmax_kN
            print(f'beta {beta}: {n} n = {len(q)}, mean {q.mean():.3f}, CoV {q.std()/q.mean():.3f}, range {q.min():.2f} to {q.max():.2f}')
