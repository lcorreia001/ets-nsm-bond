function L = new_bond_law(leg, fck, k, f)
%NEW_BOND_LAW  Final bond laws of the two legs (Section 3.2 of the paper),
%   CFRP bar, deformed surface, epoxy. Units: MPa, mm.
%   L = new_bond_law('nsm', fck, k)   horizontal leg, k = groove width / bar diameter (default 2)
%   L = new_bond_law('ets', fck)      inclined leg
%   f multiplies the strength (default 1).
%   L.taum, L.sm, L.s0, L.tauf   bilinear law with residual friction:
%       tau rises to taum at sm, falls linearly to tauf at s0, then stays at tauf.
%   L.tau0, L.sa, L.qsoft        the same law in the notation of an earlier program (ets_run.m, not included). Its softening branch
%       ends at 2*tau0 and its tail is tau0*(1 + (s/sa)^qsoft); with tau0 = tauf/2, sa = s0 and
%       qsoft = 0 this is exactly the new law, so an earlier program of the authors needed no change.
if nargin < 3 || isempty(k), k = 2; end
if nargin < 4, f = 1; end
fc = fck + 8;                                        % mean cylinder strength
switch lower(leg)
    case 'nsm'                                       % rounded coefficients of the spec, section 2
        L.taum = f*exp(2.678 + 0.292*log(fc/30) + 0.026 + 0.420*log(k/2));
        L.sm = exp(-1.500 - 0.036);
        L.s0 = L.sm*(1.2 + exp(0.610 + 0.646));
    case 'ets'                                       % section 3, v2
        L.taum = f*exp(2.760)*sqrt(fc/30);
        L.sm = 0.219;
        L.s0 = 4.77*L.sm;
    otherwise
        error('new_bond_law:leg', 'leg must be nsm or ets');
end
L.tauf = 0.15*L.taum;
L.tau0 = L.tauf/2;  L.sa = L.s0;  L.qsoft = 0;
end
