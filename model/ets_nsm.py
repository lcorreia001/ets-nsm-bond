"""Finite element version of the ETS/NSM bent-bar model, with one bond law per segment and shear deformation of the bar.

Each segment is an elastic Timoshenko beam on a bond (axial) and concrete (transverse) nonlinear foundation;
free end: N = V = M = 0; loaded end: imposed slip, v = 0 and rotation of the section = 0. Units: N, mm, MPa.

The two segments are connected by a circular transition, tangent to both and discretised in short straight elements. Lh and
Li are measured to the intersection of the two axes. The transition is defined by its tangent length T (option `tangent`), with
a radius T/tan(theta/2), or by its radius r (option `r`); without both, the bend is sharp. Half of the transition has the
bond law of each segment. At each change of direction: continuity of u, v and rotation, equilibrium of N, V and M.

The third nodal unknown is the rotation of the section. The element uses the exact shape functions of a Timoshenko
beam without distributed load. The laws of the foundation are path independent, so each increment of slip is a minimum
of the potential energy, found by Newton iterations with a banded LDL' factorisation, a shift when the tangent is not
positive definite, and an energy line search. A snap-back therefore appears as a jump to the next stable equilibrium.

Bond laws (odd in slip), rows of 5 numbers:
  new (kind 1): tau_m, s_m, s_0, tau_f -> bilinear part plus friction (paper)
  old (kind 0): tau_m, s_m, s_a, tau_0 -> trilinear, with tail tau_0 (1 + s_a/s)
"""
import math
import numpy as np
from numba import njit

@njit(cache=True)
def bond(s, L):
    """stress, tangent, potential"""
    a = abs(s); sg = 1.0 if s >= 0 else -1.0
    tm, sm = L[1], L[2]
    if L[0] == 1.0:
        s0, tf = L[3], L[4]; tb = tm - tf
        if a <= sm:
            return sg*tm*a/sm, tm/sm, 0.5*tm*a*a/sm
        W = 0.5*tm*sm
        if a <= s0:
            k = tb/(s0 - sm)
            t = tb - k*(a - sm)
            return sg*(t + tf), -k, W + 0.5*(tb + t)*(a - sm) + tf*(a - sm)
        return sg*tf, 0.0, W + 0.5*tb*(s0 - sm) + tf*(a - sm)
    sa, t0 = L[3], L[4]
    if a <= sm:
        return sg*tm*a/sm, tm/sm, 0.5*tm*a*a/sm
    W = 0.5*tm*sm
    if a < sa:
        k = (tm - 2*t0)/(sa - sm); t = tm - k*(a - sm)
        return sg*t, -k, W + 0.5*(tm + t)*(a - sm)
    W += 0.5*(tm + 2*t0)*(sa - sm)
    return sg*t0*(1 + sa/a), -t0*sa/(a*a), W + t0*(a - sa) + t0*sa*math.log(a/sa)

@njit(cache=True)
def found(v, k, vm, va):
    a = abs(v); sg = 1.0 if v >= 0 else -1.0
    if a <= vm: return k*v, k, 0.5*k*a*a
    if a < va: return sg*k*vm, 0.0, 0.5*k*vm*vm + k*vm*(a - vm)
    return sg*k*vm*va/a, -k*vm*va/(a*a), 0.5*k*vm*vm + k*vm*(va - vm) + k*vm*va*math.log(a/va)

GP = np.array([0.5 - 0.5*math.sqrt(0.6), 0.5, 0.5 + 0.5*math.sqrt(0.6)])
GW = np.array([5/18, 8/18, 5/18])

@njit(cache=True)
def element(q, h, EA, EI, G, per, L, k, vm, va, want_K):
    """q = [u1,v1,r1,u2,v2,r2] in leg axes -> energy, end forces, tangent"""
    f = np.zeros(6); K = np.zeros((6, 6)); B = np.zeros(6); S = np.zeros(6)
    KS = G; G = 12*EI/(KS*h*h)          # KS = kappa*G_LT*A_f; from here on G is the shear parameter phi
    e = (q[3] - q[0])/h
    W = 0.5*EA*e*e*h
    f[0] = -EA*e; f[3] = EA*e
    K[0, 0] = K[3, 3] = EA/h; K[0, 3] = K[3, 0] = -EA/h
    ix = (1, 2, 4, 5)
    for g in range(3):
        z = GP[g]; w = GW[g]*h
        s = (1 - z)*q[0] + z*q[3]
        B[0] = 0; B[3] = 0
        N = ((1 - 3*z*z + 2*z**3 + G*(1-z))/(1+G), h*(z - 2*z*z + z**3 + .5*G*(z-z*z))/(1+G), (3*z*z - 2*z**3 + G*z)/(1+G), h*(z**3 - z*z + .5*G*(z*z-z))/(1+G))
        ph = G/(1+G)
        D = (-ph/h, -.5*ph, ph/h, -.5*ph)
        C = ((-6 + 12*z)/h**2/(1+G), (-4 + 6*z - G)/h/(1+G), (6 - 12*z)/h**2/(1+G), (6*z - 2 + G)/h/(1+G))
        v = 0.0; dv = 0.0; c = 0.0
        for i in range(4):
            v += N[i]*q[ix[i]]; dv += D[i]*q[ix[i]]; c += C[i]*q[ix[i]]
        t, kt, wt = bond(s, L)
        p, kp, wp = found(v, k, vm, va)
        W += w*(per*wt + wp + 0.5*EI*c*c + 0.5*KS*dv*dv)
        a0 = 1 - z; a1 = z
        f[0] += w*per*t*a0; f[3] += w*per*t*a1
        K[0, 0] += w*per*kt*a0*a0; K[0, 3] += w*per*kt*a0*a1
        K[3, 0] += w*per*kt*a0*a1; K[3, 3] += w*per*kt*a1*a1
        for i in range(4):
            f[ix[i]] += w*(EI*c*C[i] + p*N[i] + KS*dv*D[i])
            if want_K:
                for j in range(4):
                    K[ix[i], ix[j]] += w*(EI*C[i]*C[j] + kp*N[i]*N[j] + KS*D[i]*D[j])
    return W, f, K

@njit(cache=True)
def rot_in(q, c, s):          # node 2: axes of the next element -> axes of this element
    a = q[3]; b = q[4]
    q[3] = c*a + s*b; q[4] = c*b - s*a

@njit(cache=True)
def assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, want_K, R, A, F):
    """R residual, A lower band (A[i, j] = K[i, i-j]), F element end forces in the axes of the element.
    ni: elements with the ETS law; C, S: cosine and sine of the change of direction at the end of each element"""
    W = 0.0
    R[:] = 0
    if want_K: A[:] = 0
    q = np.zeros(6)
    for e in range(nn - 1):
        for i in range(6): q[i] = Q[3*e + i]
        c = C[e]; s = S[e]; kink = s != 0.0
        if kink: rot_in(q, c, s)
        w, f, K = element(q, H[e], EA, EI, G, per, Li if e < ni else Lh, kf[0], kf[1], kf[2], want_K)
        W += w
        for i in range(6): F[e, i] = f[i]
        if kink:
            a, b = f[3], f[4]
            f[3] = c*a - s*b; f[4] = s*a + c*b
            if want_K:
                for i in range(6):
                    a, b = K[i, 3], K[i, 4]
                    K[i, 3] = c*a - s*b; K[i, 4] = s*a + c*b
                for i in range(6):
                    a, b = K[3, i], K[4, i]
                    K[3, i] = c*a - s*b; K[4, i] = s*a + c*b
        for i in range(6):
            R[3*e + i] += f[i]
            if want_K:
                for j in range(i + 1): A[3*e + i, i - j] += K[i, j]
    return W

@njit(cache=True)
def ldl_solve(A, R, n, x, M, shift, D0):
    """Solve (K + shift*D0) x = -R by banded LDL'; False if not positive definite"""
    for i in range(n):
        lo = max(0, i - 5)
        for j in range(lo, i + 1):
            t = A[i, i - j]
            if i == j: t += shift*D0[i]
            for m in range(max(lo, j - 5), j):
                t -= M[i, i - m]*M[j, j - m]*M[m, 0]
            if i == j:
                if t <= 1e-12*D0[i]: return False
                M[i, 0] = t
            else:
                M[i, i - j] = t/M[j, 0]
    for i in range(n):
        t = -R[i]
        for m in range(max(0, i - 5), i): t -= M[i, i - m]*x[m]
        x[i] = t
    for i in range(n): x[i] /= M[i, 0]
    for i in range(n - 1, -1, -1):
        for m in range(i + 1, min(n, i + 6)): x[i] -= M[m, m - i]*x[m]
    return True

@njit(cache=True)
def solve_step(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, R, A, F, M, x, D0, Qt, Rt):
    """Newton minimisation with the last 3 dofs prescribed. Returns converged flag, iterations."""
    n = 3*(nn - 1)
    scale = per*max(Lh[1], Li[1])*H.max()
    for it in range(400):
        W = assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, True, R, A, F)
        r = 0.0
        for i in range(n):
            t = abs(R[i])
            if i % 3 == 2: t /= 10.0
            r = max(r, t)
        shift = 0.0
        ok = ldl_solve(A, R, n, x, M, 0.0, D0)
        if r < 1e-8*scale and ok: return True, it
        while not ok:
            shift = max(1e-5, 4*shift)
            ok = ldl_solve(A, R, n, x, M, shift, D0)
        g = 0.0
        for i in range(n): g += R[i]*x[i]
        a = 1.0
        if r < 1e-8*scale:            # stationary but unstable: push off
            for i in range(n): Q[i] += 1e-6*x[i]
            if it > 50: return True, it
            continue
        while True:
            Qt[:] = Q
            for i in range(n): Qt[i] += a*x[i]
            Wt = assemble(Qt, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, False, Rt, A, F)
            if Wt <= W + 1e-4*a*g + 1e-13*abs(W) or a < 1e-6: break
            a *= 0.5
        Q[:] = Qt
    return False, 400

def mesh(lh, li, theta, r, T, hmax, ha):
    """element lengths, change of direction at the end of each element, number of ETS elements, first and last node of the bend"""
    if T is None: T = r*math.tan(theta/2)
    La = 2*T if theta == 0 else theta*T/math.tan(theta/2)
    if T > min(lh, li): raise ValueError('the transition does not fit in the segments')
    n = 20 if T == 0 else 4
    a, b = li - T, lh - T
    ni = max(n, math.ceil(a/hmax)) if a > 1e-9 else 0
    nh = max(n, math.ceil(b/hmax)) if b > 1e-9 else 0
    na = 2*max(4, math.ceil(La/2/ha)) if T > 0 else 0
    H = np.r_[np.full(ni, a/max(ni, 1)), np.full(na, La/max(na, 1)), np.full(nh, b/max(nh, 1))]
    an = np.r_[np.full(ni, theta), theta*(1 - (np.arange(na) + .5)/max(na, 1)), np.zeros(nh)]
    return H, np.r_[an[:-1] - an[1:], 0.0], ni + na//2, ni, ni + na


@njit(cache=True)
def run_core(H, C, S, ni, n1, n2, d, E, Nu, Vu, Mu, beta, G, Lh, Li, kf, du, umax, drop, U, P, UT, XT, SEC):
    nn = H.size + 1
    Ar = math.pi*d*d/4; I = math.pi*d**4/64; per = math.pi*d; EA = E*Ar; EI = E*I
    N3 = 3*nn; Q = np.zeros(N3); Qt = np.zeros(N3); R = np.zeros(N3); Rt = np.zeros(N3); x = np.zeros(N3)
    A = np.zeros((N3, 6)); M = np.zeros((N3, 6)); F = np.zeros((nn - 1, 6)); D0 = np.zeros(N3)
    assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, True, R, A, F)
    D0[:] = A[:, 0]
    Pmax = 0.0; nbad = 0; j = 0; jr = -1
    while j < U.size and j*du <= umax + 1e-9:
        Q[N3 - 3] = j*du
        ok, it = solve_step(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, R, A, F, M, x, D0, Qt, Rt)
        assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, C, S, False, Rt, A, F)
        if not ok: nbad += 1
        U[j] = j*du; P[j] = F[nn - 2, 3]
        best = 0.0; pos = 0.0
        for e in range(nn - 1):
            for k in (0, 3):
                b = beta if n1 <= e + (k == 3) <= n2 else 1.0       # sections of the bend
                fn, fv, fm = F[e, k], F[e, k + 1], F[e, k + 2]
                j_ = e + (k == 3)
                if n1 < n2 and n1 <= j_ <= n2:      # curved bar: mean of the two elements of the node; at the ends, the straight one
                    if (j_ == n1 and k == 0 and n1 > 0) or (j_ == n2 and k == 3 and n2 < nn - 1): continue
                    o = nn if j_ == n1 or j_ == n2 else e + 1 if k == 3 else e - 1
                    if 0 <= o < nn - 1: fn, fv, fm = .5*(fn - F[o, 3 - k]), .5*(fv - F[o, 4 - k]), .5*(fm - F[o, 5 - k])
                n_, v_, m_ = fn/Nu/b, fv/Vu, fm/Mu/b
                t = abs(n_) + abs(v_) + abs(m_)
                if t > best:
                    best = t; pos = H[:e + (k == 3)].sum()
                    SEC[j, 0] = abs(n_); SEC[j, 1] = abs(v_); SEC[j, 2] = abs(m_)
        SEC[j, 3] = math.hypot(F[min(n2, nn - 2), 0], F[min(n2, nn - 2), 1]); SEC[j, 4] = math.hypot(F[n1, 0], F[n1, 1])
        UT[j] = best; XT[j] = pos
        Pmax = max(Pmax, P[j]); j += 1
        if best > 1.0: jr = j - 1; break
        if P[j - 1] < (1 - drop)*Pmax: break
    return j, jr, nbad

def new_law(tau_m, s_m, eta, rf=0.15):
    return np.array([1.0, tau_m, s_m, eta*s_m, rf*tau_m])

def old_law(tau_m, s_m, s_a, tau_0):
    return np.array([0.0, tau_m, s_m, s_a, tau_0])

TANGENT = 4.0     # tangent length of the transition of the paper / bar diameter (0 = sharp bend)

def foundation(d, fck, cf=1.0):
    kf = 127*cf*math.sqrt(fck)/d**(2/3); vm = 3*fck/kf
    return np.array([kf*d, vm, 1.5*vm])

def run(lh, li, theta_deg, d, E, ffu, fck, law_h, law_i, tau_u=370.0, G_LT=4000.0, kappa=0.9, hmax=2.5, du=0.01,
        umax=15.0, drop=0.2, kf=None, r=0.0, tangent=None, beta=1.0, ha=2.0):
    """G_LT = shear modulus of the bar [MPa]; None neglects the shear deformation (Euler-Bernoulli beam).
    r or tangent = radius or tangent length of the transition [mm]; beta = factor on the tensile and bending
    strengths of the sections of the bend;
    hmax, ha = largest element in the segments and in the transition [mm]."""
    KS = kappa*(1e9 if G_LT is None else G_LT)*math.pi*d*d/4
    n = int(round(umax/du)) + 2
    U = np.zeros(n); P = np.zeros(n); UT = np.zeros(n); XT = np.zeros(n); SEC = np.zeros((n, 5))
    kf = foundation(d, fck) if kf is None else np.asarray(kf, float)
    H, turn, ne, n1, n2 = mesh(float(lh), float(li), math.radians(theta_deg), r, tangent, hmax, ha)
    Ar = math.pi*d*d/4; Nu = ffu*Ar; Mu = ffu*math.pi*d**3/32
    m, jr, bad = run_core(H, np.cos(turn), np.sin(turn), ne, n1, n2, float(d), float(E), Nu, float(tau_u*Ar), Mu, float(beta), float(KS),
                          law_h, law_i, kf, float(du), float(umax), float(drop), U, P, UT, XT, SEC)
    U, P, UT, XT, SEC = U[:m], P[:m], UT[:m], XT[:m], SEC[:m]
    out = dict(x_bend=(H[:n1].sum(), H[:n2].sum()), length=H.sum(), u=U, P=P, util=UT, sec_all=SEC, x_all=XT, n_bad=bad, u_rup=None, P_rup=None)
    k = int(np.argmax(P[:jr] if jr > 0 else P)); Pc, uc = P[k], U[k]; mode = 'Debonding'
    if jr > 0:
        w = (1 - UT[jr-1])/(UT[jr] - UT[jr-1])
        ur, Pr = U[jr-1] + w*du, P[jr-1] + w*(P[jr] - P[jr-1])
        out.update(u_rup=ur, P_rup=Pr, x_rup=XT[jr])
        if Pr >= Pc: Pc, uc, k, mode = Pr, ur, jr, 'Rupture'
        else: mode = 'Debonding then rupture'
    elif not P[-1] < (1 - drop)*P.max(): mode = 'Debonding (no 20% drop up to umax)'
    out.update(capacity=Pc, u_cap=uc, mode=mode, sec=SEC[k], util_cap=min(UT[k], 1.0), x_crit=XT[k])
    return out
