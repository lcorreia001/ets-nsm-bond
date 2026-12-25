function [Pmax, uP] = straight_shooting(lh, li, d, E, Lh, Li)
%STRAIGHT_SHOOTING  Capacity of a straight bar (theta = 0) without bvp4c, as a cross-check.
%   Integrates E*A*s'' = per*tau(s) with RK4 from the free end (s' = 0) of the inclined leg to
%   the loaded end of the horizontal leg, for a sweep of free-end slips. Units N, mm, MPa.
A = pi*d^2/4;  per = pi*d;  c = per/(E*A);
s0 = [logspace(-9,-3,1500) linspace(0.001,3,12000)];      % free-end slip, vectorised sweep
y = s0;  z = zeros(size(s0));
legs = {li, Li; lh, Lh};
for i = 1:2
    n = 400;  h = legs{i,1}/n;  L = legs{i,2};
    f = @(s) c*tau(s, L);
    for j = 1:n
        k1 = z;            m1 = f(y);
        k2 = z + h/2*m1;   m2 = f(y + h/2*k1);
        k3 = z + h/2*m2;   m3 = f(y + h/2*k2);
        k4 = z + h*m3;     m4 = f(y + h*k3);
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4);
        z = z + h/6*(m1 + 2*m2 + 2*m3 + m4);
    end
end
[Pmax, k] = max(E*A*z);  uP = y(k);  Pmax = Pmax/1e3;
end

function t = tau(s, L)
t = L.taum*s/L.sm;
k = s > L.sm & s < L.sa;   t(k) = L.taum - (s(k)-L.sm)*(L.taum - 2*L.tau0)/(L.sa - L.sm);
k = s >= L.sa;             t(k) = L.tau0*(1 + (s(k)/L.sa).^L.qsoft);
end
