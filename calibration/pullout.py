"""Maximum pull-out force of a straight bar, by shooting from the free end (RK4), for many tests at once."""
import numpy as np


def bond_stress(s, tm, sm, s0, tf):
    a = np.abs(s)
    tb = np.where(a <= sm, (tm - tf)*a/sm, np.clip((tm - tf)*(s0 - a)/(s0 - sm), 0, None))
    return np.sign(s)*(tb + tf*np.minimum(a/sm, 1.0))


def peaks(L, d, E, tm, sm, s0, tf, n=200, n_slip=260):
    """1-D arrays of equal length (N, mm, MPa) -> Fmax [N], loaded-end slip at Fmax [mm]."""
    L, d, E, tm, sm, s0, tf = [np.asarray(x, float)[:, None] for x in np.broadcast_arrays(L, d, E, tm, sm, s0, tf)]
    EA = E*np.pi*d**2/4
    h, k = L/n, np.pi*d/EA
    lo, hi = np.log(1e-5), np.log(np.maximum(6*s0, 6.0))
    s = np.concatenate([np.zeros_like(L), np.exp(lo + (hi - lo)*np.linspace(0, 1, n_slip)[None, :])], axis=1)
    ds = np.zeros_like(s)
    f = lambda x: k*bond_stress(x, tm, sm, s0, tf)
    for _ in range(n):
        k1s, k1d = ds, f(s)
        k2s, k2d = ds + h/2*k1d, f(s + h/2*k1s)
        k3s, k3d = ds + h/2*k2d, f(s + h/2*k2s)
        k4s, k4d = ds + h*k3d, f(s + h*k3s)
        s, ds = s + h/6*(k1s + 2*k2s + 2*k3s + k4s), ds + h/6*(k1d + 2*k2d + 2*k3d + k4d)
    F = EA*ds
    r = np.arange(len(F))
    i = np.clip(F.argmax(1), 1, F.shape[1] - 2)
    y0, y1, y2 = F[r, i-1], F[r, i], F[r, i+1]           # parabola through the highest point and its neighbours
    den = y0 - 2*y1 + y2
    t = np.clip(np.where(den != 0, 0.5*(y0 - y2)/np.where(den == 0, 1, den), 0.0), -1, 1)
    return y1 - 0.25*(y0 - y2)*t, s[r, i] + t*0.5*(s[r, i+1] - s[r, i-1])
