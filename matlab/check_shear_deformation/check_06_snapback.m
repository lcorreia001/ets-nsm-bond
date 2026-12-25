%CHECK_06  The one mismatch of check_05: d 8, lh 300, li 200, theta 90 without shear deformation.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
c = struct('d',8, 'lh',300, 'li',200, 'theta_deg',90, 'G_LT',Inf);
if isempty(gcp('nocreate')), parpool('Processes', 3); end
F(1) = parfeval(@ets_run_shear, 1, c, N, E, 'runon',false);
F(2) = parfeval(@ets_run_shear, 1, c, N, E, 'runon',false, 'n',100, 'tol',1e-5);
F(3) = parfeval(@ets_run_shear, 1, c, N, E, 'runon',false, 'du',0.0025);
wait(F, 'finished', 120);
for i = 1:3
    if ~strcmp(F(i).State,'finished') || ~isempty(F(i).Error), cancel(F(i)); fprintf('setting %d not solved\n', i); continue, end
    r = fetchOutputs(F(i));  k = r.u > 1.855;
    fprintf('setting %d: F %.3f at %.3f, rupture %.3f mm %.2f kN, %s, failed %d rejected %d\n', i, r.P_kN, r.u_mm, r.u_rup_mm, r.P_rup_kN, r.mode, r.n_fail, r.n_rejected);
    fprintf('   %.4f %.2f\n', [r.u(k); r.P(k)]);
end
