%CHECK_10  The case of the 42-case grid that disagreed: d 10, lh 50, li 200, theta 0.
%   A straight bar has a third, independent solution (RK4 shooting), which decides which is right.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
[Ps, us] = straight_shooting(50, 200, 10, 150e3, N, E);
fprintf('shooting: largest load of all solutions %.3f kN at %.3f mm\n', Ps, us);
c = struct('d',10, 'lh',50, 'li',200, 'theta_deg',0);
set = {50,1e-4,0.005; 50,1e-5,0.005; 100,1e-5,0.005; 50,1e-4,0.01};
if isempty(gcp('nocreate')), parpool('Processes', 4); end
F(1:4) = parallel.FevalFuture;
for j = 1:4, F(j) = parfeval(@ets_run_shear, 1, c, N, E, 'runon',false, 'n',set{j,1}, 'tol',set{j,2}, 'du',set{j,3}); end
wait(F, 'finished', 70);
for j = 1:4
    fprintf('n %d tol %.0e du %.3f: ', set{j,:});
    if ~strcmp(F(j).State,'finished') || ~isempty(F(j).Error), cancel(F(j)); fprintf('not finished\n'); continue, end
    r = fetchOutputs(F(j));  dP = diff(r.P);
    fprintf('F %.3f kN at %.3f mm, %d steps, warn %d, skipped %d, rejected %d\n', r.P_kN, r.u_mm, r.n_steps, r.n_warn, r.n_fail, r.n_rejected);
    [~, i] = max(dP(100:end));  i = i + 99;  k = max(1,i-6):min(numel(r.u),i+6);
    fprintf('   %.3f %.3f\n', [r.u(k); r.P(k)]);
end
