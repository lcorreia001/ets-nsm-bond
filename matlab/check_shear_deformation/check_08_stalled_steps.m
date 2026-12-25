%CHECK_08  The steps where bvp4c stalled with a mesh limit of 15000 points, with the limit of 2000.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
c = {struct('d',10,'lh',200,'li',300,'theta_deg',1), {}; ...
     struct('d',10,'lh',300,'li',200,'theta_deg',86), {}; ...
     struct('d',8,'lh',300,'li',200,'theta_deg',90,'G_LT',Inf), {'du',0.0025,'runon',false}};
if isempty(gcp('nocreate')), parpool('Processes', 3); end
F(1:3) = parallel.FevalFuture;
for i = 1:3, F(i) = parfeval(@ets_run_shear, 1, c{i,1}, N, E, c{i,2}{:}); end
wait(F, 'finished', 100);
for i = 1:3
    if ~strcmp(F(i).State,'finished') || ~isempty(F(i).Error), cancel(F(i)); fprintf('case %d not solved\n', i); continue, end
    r = fetchOutputs(F(i));
    fprintf('case %d: F %.3f at %.3f, rupture %.3f mm %.2f kN, %s, skipped %d (rejected %d), reached end %d, %.0f s\n', i, r.P_kN, r.u_mm, r.u_rup_mm, r.P_rup_kN, r.mode, r.n_fail, r.n_rejected, r.reached_end, r.time_s);
end
