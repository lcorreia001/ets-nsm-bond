"""Variant of ets_nsm.py used for the influence of the assumptions at the bend (paper, Section 5.3).

Written before the transition was included in ets_nsm.py and kept as a second version of the program: each element has its own
inclination and the unknowns are in global axes. Same results as ets_nsm.py for the same bend. Additional options: rupture
criterion, bond law of the transition, free rotation at the loaded end and reversal of the slip. Units: N, mm, MPa.
"""
import math
import numpy as np
from numba import njit
from ets_nsm import mesh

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
def assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, c, s, want_K, R, A, F):
    W=0.0; R[:]=0
    if want_K: A[:]=0
    q=np.zeros(6); T=np.zeros((6,6)); 
    for e in range(nn-1):
        T[:]=0; T[2,2]=T[5,5]=1.0
        for b in (0,3):
            T[b,b]=c[e];T[b,b+1]=s[e];T[b+1,b]=-s[e];T[b+1,b+1]=c[e]
        for i in range(6):
            q[i]=0.0
            for j in range(6): q[i]+=T[i,j]*Q[3*e+j]
        w,f,K=element(q,H[e],EA,EI*c[nn-1+e],G,per,Li if e<ni else Lh,kf[0],kf[1],kf[2],want_K)
        W+=w
        for i in range(6): F[e,i]=f[i]
        for i in range(6):
            for m in range(6): R[3*e+i]+=T[m,i]*f[m]
        if want_K:
            KK=T.T@K@T
            for i in range(6):
                for j in range(i+1): A[3*e+i,i-j]+=KK[i,j]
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
def solve_step(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, c, s, R, A, F, M, x, D0, Qt, Rt):
    """Newton minimisation with the last 3 dofs prescribed. Returns converged flag, iterations."""
    n = 3*(nn - 1)
    scale = per*max(Lh[1], Li[1])*H.max()
    for it in range(400):
        W = assemble(Q, ni, nn, H, EA, EI, G, per, Lh, Li, kf, c, s, True, R, A, F)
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
            Wt = assemble(Qt, ni, nn, H, EA, EI, G, per, Lh, Li, kf, c, s, False, Rt, A, F)
            if Wt <= W + 1e-4*a*g + 1e-13*abs(W) or a < 1e-6: break
            a *= 0.5
        Q[:] = Qt
    return False, 400


@njit(cache=True)
def core2(H,c,s,ni,n1,n2,d,E,Nu,Vu,Mu,be,KS,Lh,Li,kf,du,umax,rule,drop,P,UT,SEC,XT,REV):
    nn=H.size+1
    Ar=math.pi*d*d/4; I=math.pi*d**4/64; per=math.pi*d; EA=E*Ar; EI=E*I; G=KS
    N3=3*nn; Q=np.zeros(N3);Qt=np.zeros(N3);R=np.zeros(N3);Rt=np.zeros(N3);x=np.zeros(N3)
    A=np.zeros((N3,6));M=np.zeros((N3,6));F=np.zeros((nn-1,6));D0=np.zeros(N3);amax=np.zeros(nn)
    assemble(Q,ni,nn,H,EA,EI,G,per,Lh,Li,kf,c,s,True,R,A,F); D0[:]=A[:,0]
    j=0;jr=-1;Pm=0.0;bad=0
    while j<P.size and j*du<=umax+1e-9:
        Q[N3-3]=j*du
        ok,it=solve_step(Q,ni,nn,H,EA,EI,G,per,Lh,Li,kf,c,s,R,A,F,M,x,D0,Qt,Rt)
        assemble(Q,ni,nn,H,EA,EI,G,per,Lh,Li,kf,c,s,False,Rt,A,F)
        if not ok: bad+=1
        P[j]=F[nn-2,3];best=0.0
        for i in range(nn-1):
            u=abs(c[i]*Q[3*i]+s[i]*Q[3*i+1])
            if u>amax[i]: amax[i]=u
            elif amax[i]>Lh[2]: REV[j]=max(REV[j],amax[i]-u)
        for e in range(nn-1):
            for k in (0,3):
                bb=be if n1<=e+(k==3)<=n2 else 1.0
                fn,fv,fm=F[e,k],F[e,k+1],F[e,k+2];j_=e+(k==3);o=e+1 if k==3 else e-1
                if n1<n2 and ((j_==n1 and k==0 and n1>0) or (j_==n2 and k==3 and n2<nn-1)): continue
                if n1<n2 and n1<j_<n2 and 0<=o<nn-1: fn,fv,fm=.5*(fn-F[o,3-k]),.5*(fv-F[o,4-k]),.5*(fm-F[o,5-k])
                n_,v_,m_=abs(fn)/Nu/bb,abs(fv)/Vu,abs(fm)/Mu/bb
                if rule==0: t=n_+v_+m_
                elif rule==1: t=math.sqrt((n_+m_)**2+v_*v_)
                else: t=n_+m_
                if t>best: best=t;SEC[j,0]=n_;SEC[j,1]=v_;SEC[j,2]=m_;XT[j]=H[:e+(k==3)].sum()
        UT[j]=best;Pm=max(Pm,P[j]);j+=1
        if best>1.0: jr=j-1;break
        if P[j-1]<(1-drop)*Pm:break
    return j,jr,bad

def new_law(tau_m,s_m,eta,rf=0.15): return np.array([1.0,tau_m,s_m,eta*s_m,rf*tau_m])
def foundation(d,fck,cf=1.0,pf=3.0,va=1.5):
    kf=127*cf*math.sqrt(fck)/d**(2/3);vm=pf*fck/kf
    return np.array([kf*d,vm,va*vm])
def run(lh,li,th,d=10.,E=150e3,ffu=2000.,fck=25.,law_h=None,law_i=None,tau_u=370.,r=0.,rule=0,beta=1.0,kf=None,free=False,umax=15.,du=.01,hm=2.5,drop=1.1,G_LT=4000.,tangent=None,ha=2.,bend_law=None):
    """Peak force F [kN], slip u at F [mm] and mode ('rup' = rupture at F, 'deb' = debonding first, 'deb+rup' = both).
    rule: 0 linear N-V-M interaction, 1 (N+M)^2 + V^2, 2 N+M only. kf: foundation(d, fck, cf, pf, va), with cf = factor of
    the stiffness, pf = plateau/fck and va = end of the plateau/vm. free = True releases the rotation at the loaded end.
    bend_law: 'nsm' or 'ets' assigns a single bond law to the transition (default: half with each law)."""
    t=math.radians(th);H,_,ne,n1,n2=mesh(float(lh),float(li),t,r,tangent,hm,ha);na=n2-n1
    ne={'nsm':n1,'ets':n2}.get(bend_law,ne)
    an=np.r_[np.full(n1,t),t*(1-(np.arange(na)+.5)/max(na,1)),np.zeros(H.size-n2)]
    ei=np.ones(H.size)
    if free: H=np.r_[H,.5];an=np.r_[an,0.];ei=np.r_[ei,1e-4]
    c=np.r_[np.cos(an),ei];s=-np.sin(an)
    Ar=math.pi*d*d/4;n=int(umax/du)+2;P=np.zeros(n);U=np.zeros(n);S=np.zeros((n,3));X=np.zeros(n);RV=np.zeros(n)
    m,jr,bad=core2(H,c,s,ne,n1,n2,d,E,ffu*Ar,tau_u*Ar,ffu*math.pi*d**3/32,float(beta),.9*G_LT*Ar,law_h,law_i,foundation(d,fck) if kf is None else kf,du,umax,rule,drop,P,U,S,X,RV)
    P=P[:m];k=int(P.argmax());o=dict(F=P[k]/1e3,u=k*du,mode='deb',ur=None,sec=S[k].round(2),bad=bad,x=X[k],rev=RV[:k+1].max(),revall=RV[:m].max(),lt=H[:n2].sum())
    if jr>0:
        w=(1-U[jr-1])/(U[jr]-U[jr-1]);Pr=(P[jr-1]+w*(P[jr]-P[jr-1]))
        o['ur']=(jr-1+w)*du
        k=int(P[:jr].argmax())
        if Pr>=P[k]: o.update(F=Pr/1e3,u=o['ur'],mode='rup')
        else:o.update(F=P[k]/1e3,u=k*du,mode='deb+rup')
    return o
