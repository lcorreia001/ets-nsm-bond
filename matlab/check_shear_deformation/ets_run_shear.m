function r = ets_run_shear(c, Lh, Li, varargin)
%ETS_RUN_SHEAR  Pull-out of the ETS/NSM bent bar with shear deformation of the bar (bvp4c).
%   Each segment is a Timoshenko beam on the bond (axial) and concrete (transverse) springs, with
%   its own bond law. Units N, mm, MPa.
%
%   c        struct: lh, li, d, theta_deg; optional E (150e3), ffu (2000), tau_u (370), fck (25),
%            G_LT (4000; Inf = no shear deformation, as in ets_run.m), kappa (0.9)
%   Lh, Li   bond laws of the horizontal and inclined segment, from new_bond_law.m
%   Options  n 50, tol 1e-4, du 0.005 (slip step), drop 0.2,
%            runon true: after a load drop larger than 'drop' go on, with step du2 = 0.02 mm, to
%            bar rupture or umax = 15 mm, to know whether the bar ruptures later.
%
%   Equations in each segment (x along the bar, from the free end to the loaded end)
%       u' = N/EA            N' = per*tau(u)
%       v' = phi + V/KS      V' = q(v)          KS = kappa*G_LT*A
%       phi' = M/EI          M' = -V
%   free end N = M = V = 0; bend: continuity of the displacements and rotation, equilibrium of
%   N, V, M; loaded end: imposed slip, v = 0, phi = 0.
%
%   Same rules as the Python model (this repository): Fmax is the highest load up to bar
%   rupture (N/Nu + V/Vu + M/Mu = 1, interpolated) or up to a 20 % load drop.
%   r.mode: Rupture | Debonding then rupture | Debonding
ip = inputParser;
ip.addParameter('n',50);     ip.addParameter('tol',1e-4);   ip.addParameter('du',0.005);
ip.addParameter('du2',0.02); ip.addParameter('umax',15);    ip.addParameter('drop',0.2);
ip.addParameter('runon',true); ip.addParameter('Nmax',2000);   % a step that needs more mesh points is skipped (it can stall)
ip.parse(varargin{:});  o = ip.Results;  t0 = tic;
def = struct('E',150e3, 'ffu',2000, 'tau_u',370, 'fck',25, 'G_LT',4000, 'kappa',0.9);
for f = fieldnames(def)', if ~isfield(c,f{1}), c.(f{1}) = def.(f{1}); end, end

A = pi*c.d^2/4;  I = pi*c.d^4/64;
a.EA = c.E*A;  a.EI = c.E*I;  a.per = pi*c.d;
a.invKS = 1/(c.kappa*c.G_LT*A);                     % 0 for G_LT = Inf
kf = 127*sqrt(c.fck)/c.d^(2/3);                     % foundation, as in ets_params.m
a.k = kf*c.d;  a.vm = 3*c.fck/kf;  a.va = 1.5*a.vm;
Nu = c.ffu*A;  Vu = c.tau_u*A;  Mu = c.ffu*pi*c.d^3/32;
a.S = [Nu Vu Mu];                                   % N, V, M are divided by these in the solver
a.Lh = Lh;  a.Li = Li;  a.lh = c.lh;  a.li = c.li;
a.c = cosd(c.theta_deg);  a.s = sind(c.theta_deg);

g = (10.^linspace(0,1,o.n)-1)/9*0.5;                % grid of ets_run.m, finer at both ends
x = [g, 1-g(end-1:-1:1)];
opts = bvpset('RelTol',o.tol, 'AbsTol',o.tol, 'Nmax',o.Nmax, 'Vectorized','on');
Y = zeros(12, numel(x));
ws = warning('off','all');  cl = onCleanup(@() warning(ws));

U = 0;  P = 0;  UT = 0;  SEC = [0;0;0];  XC = 0;  ub = 0;  kd = [];
nfail = 0;  nrow = 0;  nwarn = 0;  nrej = 0;  rup = false;  P0 = [];
while ub < o.umax - 1e-9
    if isempty(kd), ub = ub + o.du; else, ub = min(ub + o.du2, o.umax); end
    % First guess: the last solution. If that fails (the load is about to drop suddenly), second
    % guess: the whole bar slides by ub against friction only.
    slide = zeros(12, numel(x));  slide([1 7],:) = ub;
    fr = a.per*[2*Li.tau0*c.li, 2*Lh.tau0*c.lh]/Nu;
    slide(2,:) = fr(1)*x;  slide(8,:) = fr(1) + fr(2)*x;
    guess = {Y, slide};  ok = false;
    for ig = 1:2
        si = bvpinit(x, zeros(12,1));  si.y = guess{ig};
        try
            sol = bvp4c(@(xx,y) ode(y,a), @(p,q) bc(p,q,a,ub), si, opts);
        catch
            continue
        end
        if sol.stats.maxres > o.tol                 % bvp4c only warns when it does not converge:
            nwarn = nwarn + 1;  continue            % such a result is not a solution, do not use it
        end
        % Every spring is stiffest at zero slip, so on the loading path the load cannot grow faster
        % than the initial stiffness. A larger rise is another solution of the equations, which
        % bvp4c can reach at a snap-back: rejected.
        if numel(P) > 1 && sol.y(8,end)*Nu - P(end) > 1.05*P(2)/U(2)*(ub - U(end))
            nrej = nrej + 1;  continue
        end
        ok = true;  break
    end
    if ~ok                                          % step skipped; the next one starts from the
        nfail = nfail + 1;  nrow = nrow + 1;        % last converged state
        if nrow > 60, break, end
        continue
    end
    nrow = 0;
    Y = deval(sol, x);
    ut = abs([Y([2 5 6],:), Y([8 11 12],:)]);       % N/Nu, V/Vu, M/Mu
    [m, k] = max(sum(ut,1));
    U(end+1) = ub;  P(end+1) = Y(8,end)*Nu;  UT(end+1) = m;  SEC(:,end+1) = ut(:,k); %#ok<AGROW>
    XC(end+1) = (k <= numel(x))*c.li*x(min(k,end)) + (k > numel(x))*(c.li + c.lh*x(max(k-numel(x),1))); %#ok<AGROW>
    if m > 1, rup = true;  break, end
    if isempty(kd) && P(end) < (1-o.drop)*max(P)
        kd = numel(P);
        if ~o.runon, break, end
    end
end

r = struct('u_rup_mm',NaN, 'P_rup_kN',NaN);
if rup
    w = (1 - UT(end-1))/(UT(end) - UT(end-1));
    U(end) = U(end-1) + w*(U(end)-U(end-1));  P(end) = P(end-1) + w*(P(end)-P(end-1));
    r.u_rup_mm = U(end);  r.P_rup_kN = P(end)/1e3;
end
last = numel(P);  if ~isempty(kd), last = kd; end
[Pm, k] = max(P(1:last));
r.P_kN = Pm/1e3;  r.u_mm = U(k);
if rup && isempty(kd) && k == numel(P), r.mode = 'Rupture';
elseif rup,                             r.mode = 'Debonding then rupture';
else,                                   r.mode = 'Debonding';
end
r.rupture_before_drop = rup && isempty(kd);
r.reached_end = rup || ~isempty(kd) && (~o.runon || ub >= o.umax - 1e-9);
r.N_Nu = SEC(1,k);  r.V_Vu = SEC(2,k);  r.M_Mu = SEC(3,k);  r.x_crit_mm = XC(k);
r.n_steps = numel(U);  r.n_warn = nwarn;  r.n_fail = nfail;  r.n_rejected = nrej;  r.u_end_mm = U(end);
r.time_s = toc(t0);  r.u = U;  r.P = P/1e3;
end

function dy = ode(y, a)
dy = [seg(y(1:6,:), a.Li, a.li, a); seg(y(7:12,:), a.Lh, a.lh, a)];
end

function dy = seg(y, L, len, a)                     % y = u, N/Nu, v, phi, V/Vu, M/Mu
S = a.S;
dy = len*[ y(2,:)*S(1)/a.EA;
           a.per*bond(y(1,:), L)/S(1);
           y(4,:) + y(5,:)*S(2)*a.invKS;
           y(6,:)*S(3)/a.EI;
           found(y(3,:), a)/S(2);
          -y(5,:)*S(2)/S(3) ];
end

function res = bc(p, q, a, ub)                      % p: start, q: end of both segments
i = q(1:6);  h = p(7:12);  c = a.c;  s = a.s;  S = a.S;
res = [ p(2); p(5); p(6);                           % free end
        q(7) - ub; q(9); q(10);                     % loaded end
        h(1) - c*i(1) + s*i(3);                     % bend: displacements and rotation
        h(3) - s*i(1) - c*i(3);
        h(4) - i(4);
        h(2) - c*i(2) + s*i(5)*S(2)/S(1);           % bend: N, V, M
        h(5) - s*i(2)*S(1)/S(2) - c*i(5);
        h(6) - i(6) ];
end

function t = bond(u, L)                             % law of ets_run.m, odd in slip
b = abs(u);  t = L.taum*b/L.sm;
k = b > L.sm & b < L.sa;  t(k) = L.taum - (b(k)-L.sm)*(L.taum-2*L.tau0)/(L.sa-L.sm);
k = b >= L.sa;            t(k) = L.tau0 + L.tau0*(b(k)/L.sa).^L.qsoft;
t = sign(u).*t;
end

function q = found(v, a)
b = abs(v);  m = a.k*b;
k = b > a.vm & b < a.va;  m(k) = a.k*a.vm;
k = b >= a.va;            m(k) = a.k*a.vm*a.va./b(k);
q = sign(v).*m;
end
