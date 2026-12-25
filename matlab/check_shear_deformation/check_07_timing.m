%CHECK_07  Time per case on this computer, and Python-MATLAB agreement on 64 random cases of the
%   9,828 of the geometry study (python_random_cases.csv, drawn from D10_sharp_bend_geometry.csv).
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(here, fullfile(root,'check_new_laws'));
N = new_bond_law('nsm', 25);  E = new_bond_law('ets', 25);
c = struct('d',10, 'lh',100, 'li',200, 'theta_deg',30);
ets_run_shear(c, N, E);                                            % warm-up, not counted
for t = [0 30 60 90]
    c.theta_deg = t;  r = ets_run_shear(c, N, E);
    fprintf('one process, d 10 lh 100 li 200 theta %d: %.1f s, %d steps\n', t, r.time_s, r.n_steps);
end
T = readtable(fullfile(here,'python_random_cases.csv'), 'TextType','string');  m = height(T);
parpool('Processes', 4);
F(1:m) = parallel.FevalFuture;  tw = tic;
for i = 1:m
    F(i) = parfeval(@ets_run_shear, 1, struct('d',T.d_mm(i), 'lh',T.Lh_mm(i), 'li',T.Li_mm(i), 'theta_deg',T.theta_deg(i)), N, E);
end
wait(F, 'finished', 270);  tw = toc(tw);
C = T(:, {'d_mm','Lh_mm','Li_mm','theta_deg'});
C.F_python = T.Fmax_kN;  C.s_python = T.sl_at_Fmax_mm;  C.mode_python = T.failure_mode;
C.srup_python = T.sl_at_rupture_mm;
C.F_matlab = nan(m,1);  C.s_matlab = nan(m,1);  C.mode_matlab = repmat("not finished",m,1);
C.srup_matlab = nan(m,1);  C.n_fail = nan(m,1);  C.n_rejected = nan(m,1);  C.time_s = nan(m,1);
C.state = strings(m,1);
for i = 1:m
    C.state(i) = F(i).State;
    if ~strcmp(F(i).State,'finished') || ~isempty(F(i).Error), cancel(F(i)); continue, end
    r = fetchOutputs(F(i));
    C.F_matlab(i) = r.P_kN;  C.s_matlab(i) = r.u_mm;  C.mode_matlab(i) = r.mode;  C.srup_matlab(i) = r.u_rup_mm;
    C.n_fail(i) = r.n_fail;  C.n_rejected(i) = r.n_rejected;  C.time_s(i) = r.time_s;
end
C.dF_pct = 100*(C.F_matlab./C.F_python - 1);
writetable(C, fullfile(here,'comparison_random.csv'));
ok = ~isnan(C.time_s);
fprintf('%d of %d finished, wall %.0f s; time per case mean %.1f median %.1f max %.1f s\n', sum(ok), m, tw, mean(C.time_s(ok)), median(C.time_s(ok)), max(C.time_s(ok)));
fprintf('largest |dF| %.3f %%, largest |ds| %.4f mm, same mode %d of %d\n', max(abs(C.dF_pct(ok))), max(abs(C.s_matlab(ok)-C.s_python(ok))), sum(C.mode_matlab(ok)==C.mode_python(ok)), sum(ok));
bad = ~ok | abs(C.dF_pct) > 0.1 | C.mode_matlab ~= C.mode_python | C.n_fail > 0;
disp(C(bad,:));
