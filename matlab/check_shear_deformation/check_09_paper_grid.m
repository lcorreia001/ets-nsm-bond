%CHECK_09  Grid of 42 cases for the manuscript: d 10, li 200, lh 50:50:300, theta 0:15:90,
%   shear deformation included. python_grid_cases.csv: rows of D10_sharp_bend_geometry.csv.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
T = readtable(fullfile(here,'python_grid_cases.csv'), 'TextType','string');  m = height(T);
if isempty(gcp('nocreate')), parpool('Processes', 4); end
F(1:m) = parallel.FevalFuture;  tw = tic;
for i = 1:m
    F(i) = parfeval(@ets_run_shear, 1, struct('d',T.d_mm(i), 'lh',T.Lh_mm(i), 'li',T.Li_mm(i), 'theta_deg',T.theta_deg(i)), N, E);
end
wait(F, 'finished', 270);  tw = toc(tw);
C = T(:, {'d_mm','Lh_mm','Li_mm','theta_deg'});
C.F_python = T.Fmax_kN;  C.F_matlab = nan(m,1);  C.dF_pct = nan(m,1);
C.s_python = T.sl_at_Fmax_mm;  C.s_matlab = nan(m,1);
C.Frup_python = T.F_rupture_kN;  C.Frup_matlab = nan(m,1);
C.srup_python = T.sl_at_rupture_mm;  C.srup_matlab = nan(m,1);
C.mode_python = T.failure_mode;  C.mode_matlab = repmat("not finished",m,1);
for v = ["n_steps","n_warn","n_fail","n_rejected","time_s"], C.(v) = nan(m,1); end
for i = 1:m
    if ~strcmp(F(i).State,'finished') || ~isempty(F(i).Error), cancel(F(i)); continue, end
    r = fetchOutputs(F(i));
    C.F_matlab(i) = r.P_kN;  C.s_matlab(i) = r.u_mm;  C.Frup_matlab(i) = r.P_rup_kN;
    C.srup_matlab(i) = r.u_rup_mm;  C.mode_matlab(i) = r.mode;
    for v = ["n_steps","n_warn","n_fail","n_rejected","time_s"], C.(v)(i) = r.(v); end
end
C.dF_pct = 100*(C.F_matlab./C.F_python - 1);
writetable(C, fullfile(here,'comparison_grid.csv'));
fprintf('%d of %d finished, wall %.0f s, mean %.1f s per case\n', sum(~isnan(C.time_s)), m, tw, mean(C.time_s,'omitnan'));
fprintf('largest |dF| %.3f %%, |ds| %.4f mm, |dFrup| %.3f kN, same mode %d\n', max(abs(C.dF_pct)), max(abs(C.s_matlab-C.s_python)), max(abs(C.Frup_matlab-C.Frup_python)), sum(C.mode_matlab==C.mode_python));
for i = 1:m
    fprintf('%3d %2d | %.3f %.3f (%+.3f%%) | %.3f %.3f | %.2f %.2f | %s / %s | f%d r%d %.0fs\n', C.Lh_mm(i),C.theta_deg(i),C.F_python(i),C.F_matlab(i),C.dF_pct(i),C.s_python(i),C.s_matlab(i),C.Frup_python(i),C.Frup_matlab(i),C.mode_python(i),C.mode_matlab(i),C.n_fail(i),C.n_rejected(i),C.time_s(i));
end
