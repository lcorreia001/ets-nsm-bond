%CHECK_05  Shear deformation (G_LT 4 GPa, kappa 0.9) in MATLAB against the Python study.
%   python_shear_cases.csv: rows copied from this repository/data/D10_sharp_bend_geometry.csv
%   (the 14 cases of check_02 and the other cases of the paper's program comparison, E1).
%   Also: the same program with G_LT = Inf must return the values of ets_run.m (check_02).
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
T = readtable(fullfile(here,'python_shear_cases.csv'), 'TextType','string');
Q = readtable(fullfile(root,'check_new_laws','comparison.csv'), 'TextType','string');
m = height(T);  mq = height(Q);
if isempty(gcp('nocreate')), parpool('Processes', 4); end
cs = @(d,h,i,t,G) struct('d',d, 'lh',h, 'li',i, 'theta_deg',t, 'G_LT',G);
F(1:m+mq) = parallel.FevalFuture;
for i = 1:m
    F(i) = parfeval(@ets_run_shear, 1, cs(T.d_mm(i),T.Lh_mm(i),T.Li_mm(i),T.theta_deg(i),4000), N, E);
end
for i = 1:mq
    F(m+i) = parfeval(@ets_run_shear, 1, cs(Q.d(i),Q.lh(i),Q.li(i),Q.theta(i),Inf), N, E, 'runon',false);
end
wait(F, 'finished', 400);
R = cell(m,1);  C = T(:, {'d_mm','Lh_mm','Li_mm','theta_deg','in_check_02','in_E1'});
C.F_python = T.Fmax_kN;  C.s_python = T.sl_at_Fmax_mm;  C.Frup_python = T.F_rupture_kN;
C.srup_python = T.sl_at_rupture_mm;  C.mode_python = T.failure_mode;
C.F_matlab = nan(m,1);  C.dF_pct = nan(m,1);  C.s_matlab = nan(m,1);  C.Frup_matlab = nan(m,1);
C.srup_matlab = nan(m,1);  C.mode_matlab = strings(m,1);
for v = ["n_steps","n_warn","n_fail","u_end_mm","time_s"], C.(v) = nan(m,1); end
for i = 1:m
    if ~strcmp(F(i).State,'finished'), cancel(F(i)); C.mode_matlab(i) = "time limit"; continue, end
    if ~isempty(F(i).Error), C.mode_matlab(i) = "error: " + F(i).Error.message; continue, end
    r = fetchOutputs(F(i));  R{i} = r;
    C.F_matlab(i) = r.P_kN;  C.s_matlab(i) = r.u_mm;  C.Frup_matlab(i) = r.P_rup_kN;
    C.srup_matlab(i) = r.u_rup_mm;  C.mode_matlab(i) = r.mode;
    for v = ["n_steps","n_warn","n_fail","u_end_mm","time_s"], C.(v)(i) = r.(v); end
end
C.dF_pct = 100*(C.F_matlab./C.F_python - 1);
writetable(C, fullfile(here,'comparison_shear.csv'));  save(fullfile(here,'curves_shear.mat'), 'R', 'C');
fprintf('WITH SHEAR DEFORMATION, python | matlab\n');
for i = 1:m
    fprintf('%d%d d%2d %3d %3d %2d | F %7.3f %7.3f (%+.3f%%) | s %.3f %.3f | Frup %6.2f %6.2f srup %.3f %.3f | %s / %s | w%d f%d end %.1f %.0fs\n', ...
        C.in_check_02(i),C.in_E1(i),C.d_mm(i),C.Lh_mm(i),C.Li_mm(i),C.theta_deg(i),C.F_python(i),C.F_matlab(i),C.dF_pct(i), ...
        C.s_python(i),C.s_matlab(i),C.Frup_python(i),C.Frup_matlab(i),C.srup_python(i),C.srup_matlab(i), ...
        C.mode_python(i),C.mode_matlab(i),C.n_warn(i),C.n_fail(i),C.u_end_mm(i),C.time_s(i));
end
fprintf('WITHOUT SHEAR DEFORMATION, ets_run.m | this program with G_LT = Inf\n');
for i = 1:mq
    if ~strcmp(F(m+i).State,'finished') || ~isempty(F(m+i).Error), cancel(F(m+i)); fprintf('case %d not solved\n', i); continue, end
    r = fetchOutputs(F(m+i));
    fprintf('d%2d %3d %3d %2d | %7.3f %7.3f (%+.3f%%) | %.3f %.3f | %s / %s\n', Q.d(i),Q.lh(i),Q.li(i),Q.theta(i), ...
        Q.P_matlab(i),r.P_kN,100*(r.P_kN/Q.P_matlab(i)-1),Q.u_matlab(i),r.u_mm,Q.mode_matlab(i),r.mode);
end
