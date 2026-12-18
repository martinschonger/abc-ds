% Headless GNU Octave demo for ABC-DS (ICRA 2024).
%
% Re-runs the robot experiment configured by default in main2.m (scenario `two_obstacle`) with free
% solvers: the convex pre-stage of fvb.m (V = xi'*xi, deg_f = 1, no barrier) with SeDuMi, then the
% full bilinear problem of fvb.m (f, V, B jointly; deg_f = 5, deg_V = 2, deg_B = 4) with PENLAB
% instead of the commercial PENBMI (ABCDS_MODE=solve). The result is then checked numerically
% (Lyapunov and barrier conditions on a grid, ode45 roll-outs from the demonstration start points).
% By default (ABCDS_MODE=check) the same checks run on the authors' PENBMI result bundled in
% output/ (fast); PENLAB under Octave needs ~10-15 min per outer iteration.
%
% Data loading mirrors run_experiment.m / recorded_trajectories_to_refdata.m /
% process_recorded_trajectory.m, which rely on MATLAB-only functions (readtable, lowpass,
% arguments blocks, datetime); lowpass(vels, 100, 1e3) is approximated by a zero-phase
% Butterworth filter (signal package).

1;

function v = env_or(name, default)
v = getenv(name);
if isempty(v)
    v = default;
end
end

function res = load_recording(fullpath, yz)
% Port of process_recorded_trajectory(fullpath, "record", yz).
fid = fopen(fullpath, 'r');
fgetl(fid);
header = strsplit(strtrim(fgetl(fid)), ',');
fclose(fid);
raw = dlmread(fullpath, ',', 2, 0);
if yz
    cols = {'time', 'O_T_EE[13]', 'O_T_EE[14]', 'O_T_EE[12]', 'x', 'y', 'dx', 'dy'};
else
    cols = {'time', 'O_T_EE[12]', 'O_T_EE[13]', 'O_T_EE[14]', 'x', 'y', 'dx', 'dy'};
end
idx = zeros(1, numel(cols));
for k = 1:numel(cols)
    idx(k) = find(strcmp(header, cols{k}), 1);
end
rec_arr = raw(:, idx);

timediffs = rec_arr(2:end, 1) - rec_arr(1:end-1, 1);
velsx = (rec_arr(2:end, 2) - rec_arr(1:end-1, 2)) ./ timediffs;
velsy = (rec_arr(2:end, 3) - rec_arr(1:end-1, 3)) ./ timediffs;
vels = [velsx, velsy];
[b, a] = butter(6, 100 / (1e3 / 2));
vels = filtfilt(b, a, vels);

vel_norms = sqrt(sum(vels(:, 1).^2 + vels(:, 2).^2, 2));
vel_norm_th = 3e-6;
safety_margin_beginning = 1000;
start_idx = safety_margin_beginning + find(vel_norms(safety_margin_beginning:end) > vel_norm_th, 1);
safety_margin = 650;
start_idx = find(vel_norms(1:start_idx+safety_margin) <= vel_norm_th, 1, 'last');
tmp_end_idx = find(vel_norms(start_idx+1:end) < vel_norm_th, 1);
if isempty(tmp_end_idx)
    tmp_end_idx = length(vel_norms(start_idx+1:end)) - 1;
end
end_idx = start_idx + 1 + tmp_end_idx;
rec_arr_proc = rec_arr(start_idx:end_idx, :);
vels_proc = vels(start_idx:end_idx, :);

seconds_factor = 1e3;
rec_arr_proc(:, 1) = (rec_arr_proc(:, 1) - rec_arr_proc(1, 1)) ./ seconds_factor;
vels_proc = vels_proc .* seconds_factor;
res = [rec_arr_proc, vels_proc];
end

function rd = load_robot_refdata(root, exp_dir, num_subsamples, yz)
% Port of the 'robot' branch of run_experiment.m (+ RefData.directInit with scaling).
list = strsplit(strtrim(fileread(fullfile(root, exp_dir, 'reference_trajectories.txt'))), {"\r\n", "\n", "\r"});
Data = [];
starts = 1;
for i = 1:numel(list)
    r = load_recording(fullfile(root, list{i}), yz)';
    t_idx = 1:size(r, 2);
    didx = linspace(1, size(r, 2), num_subsamples);
    rs = zeros(size(r, 1), num_subsamples);
    for j = 1:size(r, 1)
        rs(j, :) = interp1(t_idx, r(j, :), didx);
    end
    Data = [Data, rs([2, 3, 9, 10], :)]; %#ok<AGROW>
    starts(end+1) = 1 + size(Data, 2); %#ok<AGROW>
end
M = 2;
shift = mean(Data(1:M, starts(2:end) - 1), 2);
Data(1:M, :) = Data(1:M, :) - shift;
state_maxnorm = max(sqrt(sum(Data(1:M, :).^2, 1)));
vel_maxnorm = max(sqrt(sum(Data(M+1:end, :).^2, 1)));
Data = Data ./ [repmat(state_maxnorm, M, 1); repmat(vel_maxnorm, M, 1)];
rd = struct('Data', Data, 'M', M, 'T', size(Data, 2), 'N', numel(list), ...
    'indivTrajStartIndices', starts, 'shift', shift, ...
    'state_maxnorm', state_maxnorm, 'vel_maxnorm', vel_maxnorm);
rd.xi0_mean = mean(Data(1:M, starts(1:end-1)), 2);
end

function fh = poly_str_to_fun(s)
% 'a*xi1^2*xi2 + ...' (as stored in *_result.json) -> vectorized handle of xi (2 x K).
s = strrep(s, 'xi1', 'xi(1,:)');
s = strrep(s, 'xi2', 'xi(2,:)');
s = strrep(strrep(s, '*', '.*'), '^', '.^');
fh = str2func(['@(xi) ', s]);
end

function report = check_solution(f, V, B, g_unsafe, g_init, rd, label)
% Numerical verification of the certificates and closed-loop roll-outs.
report = struct('label', label, 'ok', true);
X = rd.Data(1:rd.M, :);
lo = min(X, [], 2); hi = max(X, [], 2); rng_xy = max(hi - lo);
[gx, gy] = meshgrid(linspace(lo(1) - rng_xy, hi(1) + rng_xy, 301), linspace(lo(2) - rng_xy, hi(2) + rng_xy, 301));
G = [gx(:)'; gy(:)'];
Bg = B(G);
in_unsafe = g_unsafe(G) >= 0;
in_init = g_init(G) >= 0;
report.unsafe_pts = nnz(in_unsafe);
report.unsafe_min_B = min(Bg(in_unsafe));
report.init_max_B = max(Bg(in_init));
report.ref_max_B = max(B(X));
report.ref_frac_B_le0 = mean(B(X) <= 1e-6);
% Lyapunov decrease along f on the grid (excluding a small ball around the attractor)
Fg = f(G);
h = 1e-6;
dV = zeros(size(G));
for d = 1:2
    e = zeros(2, 1); e(d) = h;
    dV(d, :) = (V(G + e) - V(G - e)) / (2 * h);
end
Vdot = sum(dV .* Fg, 1);
away = sqrt(sum(G.^2, 1)) > 1e-2;
report.Vdot_max = max(Vdot(away));
report.V_min = min(V(G(:, away)));
% Roll-outs from the demonstration start points and the initial-set centre
x0s = [X(:, rd.indivTrajStartIndices(1:end-1)), rd.xi0_mean];
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
n_conv = 0; n_safe = 0; n_bsafe = 0;
final_err = zeros(1, size(x0s, 2));
for n = 1:size(x0s, 2)
    [~, y] = ode45(@(t, x) f(x), [0, 30], x0s(:, n), opts);
    y = y';
    final_err(n) = norm(y(:, end));
    n_conv = n_conv + (final_err(n) < 0.02);
    n_safe = n_safe + all(g_unsafe(y) < 0);
    n_bsafe = n_bsafe + all(B(y) <= 1e-6);
end
report.rollouts = size(x0s, 2);
report.converged = n_conv;
report.never_unsafe = n_safe;
report.B_nonpositive = n_bsafe;
report.max_final_err = max(final_err);
fprintf('[demo] %s: B>0 on all %d unsafe grid pts: %d (min B=%.4g); B<=0 on initial set: %d (max B=%.4g)\n', ...
    label, report.unsafe_pts, report.unsafe_min_B > 0, report.unsafe_min_B, report.init_max_B <= 1e-6, report.init_max_B);
fprintf('[demo] %s: B<=0 at reference samples: %.1f%% (max B=%.4g); V>0: %d (min %.3g); Vdot<0 on grid: %d (max %.3g)\n', ...
    label, 100 * report.ref_frac_B_le0, report.ref_max_B, report.V_min > 0, report.V_min, report.Vdot_max < 0, report.Vdot_max);
fprintf('[demo] %s: roll-outs %d: converged %d, never entered unsafe set %d, stayed in {B<=0} %d (max final |x|=%.3g)\n', ...
    label, report.rollouts, report.converged, report.never_unsafe, report.B_nonpositive, report.max_final_err);
report.ok = report.unsafe_min_B > 0 && report.init_max_B <= 1e-6 && report.Vdot_max < 0 ...
    && report.converged == report.rollouts && report.never_unsafe == report.rollouts;
end

%% ------------------------------------------------------------------ main
root = env_or('ABCDS_ROOT', fileparts(fileparts(mfilename('fullpath'))));
solvers = env_or('ABCDS_SOLVERS', '/opt/solvers');
scenario = env_or('ABCDS_SCENARIO', 'two_obstacle');
max_outer = str2double(env_or('ABCDS_MAX_OUTER', '100'));
max_inner = str2double(env_or('ABCDS_MAX_INNER', '250'));  % main2.m: UM_MAX_ITER 250
mode = env_or('ABCDS_MODE', 'check');  % check (default, seconds) | solve (free-solver pipeline)
check_only = ~strcmp(mode, 'solve');
outdir = env_or('ABCDS_OUTPUT', '');
if isempty(outdir)
    outdir = tempname();
end
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
cd(outdir);  % keep the repo root out of the current directory so the shims take precedence

pkg load signal
addpath(genpath(fullfile(solvers, 'yalmip')));
addpath(fullfile(solvers, 'sedumi'));
addpath(fullfile(solvers, 'penlab', 'source'), fullfile(solvers, 'penlab', 'utilities'), ...
    fullfile(solvers, 'penlab', 'interfaces', 'BMI'));
addpath(root);
addpath(fullfile(root, 'docker', 'octave_shims'));  % shadows mvfun2str (needs sym/vpa)
warning('off', 'all');

exp_dir = fullfile('datasets', 'robot_recordings', scenario);
fprintf('[demo] ABC-DS robot scenario "%s"; output dir %s\n', scenario, outdir);
yz = strcmp(scenario, 'box');  % main2.m: 'yz', true for box (y-z plane)
rd = load_robot_refdata(root, exp_dir, 100, yz);
fprintf('[demo] %d demonstrations, %d samples; state_maxnorm=%.6f vel_maxnorm=%.6f shift=[%.4f %.4f]\n', ...
    rd.N, rd.T, rd.state_maxnorm, rd.vel_maxnorm, rd.shift(1), rd.shift(2));

xi = sdpvar(rd.M, 1);
initial_set = {0.05^2 - sum((xi - rd.xi0_mean).^2, 1)};
[uc, um] = file2poly(fullfile(root, exp_dir, 'unsafe_set_poly.json'), xi);
unsafe_set = {uc(:)' * um};
g_unsafe = sdpvar2fun(unsafe_set{1}, xi);
g_init = @(x) 0.05^2 - sum((x - rd.xi0_mean).^2, 1);

if check_only
    paper = jsondecode(fileread(fullfile(root, 'output', '2023-09-28_025714_result.json')));
    fprintf('[demo] bundled PENBMI result 2023-09-28_025714: mse=%.6g, solver time %.0f s\n', paper.mse, paper.comp_time);
    f1 = poly_str_to_fun(paper.f_fh_str_arr{1});
    f2 = poly_str_to_fun(paper.f_fh_str_arr{2});
    f = @(x) [f1(x); f2(x)];
    V = poly_str_to_fun(paper.V_fh_str_arr);
    B = poly_str_to_fun(paper.B_fh_str_arr);
    xdot = f(rd.Data(1:2, :));
    fprintf('[demo] bundled result: MSE on our preprocessed data %.6g (paper %.6g)\n', ...
        sum(sum((xdot - rd.Data(3:4, :)).^2)) / (2 * rd.T), paper.mse);
    rep = check_solution(f, V, B, g_unsafe, g_init, rd, 'bundled PENBMI');
else
    old = cd(root);  % fvbsettings reads fvbsettings_schema.txt relative to the repo root
    penlab_opts = struct('max_outer_iter', max_outer, 'max_inner_iter', max_inner, 'outlev', 1);
    if yz
        eps_val = 1e-4;  % main2.m `box` settings (no pre-stage there)
    else
        eps_val = 1e-3;  % main2.m `two_obstacle` settings
    end
    options = fvbsettings('enable_barrier', true, ...
        'epsilon', eps_val, 'init_Bc_var', false, 'constraint_version', 3, ...
        'dataset', 'robot', 'dataset_opts', struct('exp_list', exp_dir), ...
        'enable_regularization', false, ...
        'deg_f', 5, 'deg_V', 2, 'deg_B', 4, 'deg_B_slack', 2, ...
        'enable_extra_constraint', true, 'regularization_factor', 0.01, 'seed', 1, ...
        'sdpoptions', struct('solver', 'penlab', 'penlab', penlab_opts), ...
        'sdpoptions_penbmi', struct('PBM_MAX_ITER', 100, 'PEN_UP', 0.0, 'UM_MAX_ITER', 250, 'PRECISION_2', 1e-9), ...
        'yz', yz);
    cd(old);
    pre = options;
    pre.unmatched.restrict_to_convex = 0;
    pre.deg_f = 1;
    pre.enable_barrier = false;
    rand('seed', 1); randn('seed', 1);

    if ~yz
        fprintf('[demo] stage 1/2: convex SOS pre-stage (V = xi''*xi, deg_f = 1) with SeDuMi\n');
        t0 = tic;
        [~, ~, ~, ~, ~, pre_dbg, pre_fc] = fvb(rd, 0, xi, initial_set, unsafe_set, pre);
        fprintf('[demo] stage 1 done in %.1f s, mse=%.6g\n', toc(t0), pre_dbg.mse);
        options.unmatched.fc_init = pre_fc;
        options.unmatched.fc_init_monomials = pre_dbg.f_monomials;
        options.unmatched.fc_init_sdpvar = xi;
    end

    fprintf('[demo] stage 2/2: full BMI (f deg 5, V deg 2, B deg 4) with PENLAB, max_outer_iter=%d\n', max_outer);
    t0 = tic;
    [f, V, ~, B, ~, dbg] = fvb(rd, 1, xi, initial_set, unsafe_set, options);
    t_bmi = toc(t0);
    fprintf('[demo] stage 2 done in %.1f s (solver %.1f s), mse=%.6g (paper PENBMI: 0.00584, 2299 s)\n', ...
        t_bmi, dbg.sol.solvertime, dbg.mse);
    fprintf('[demo] YALMIP status: %s\n', dbg.sol.info);
    fprintf('[demo] min eig of SOS Gram matrices: %s\n', mat2str(dbg.min_q_eigvals, 4));
    rep = check_solution(f, V, B, g_unsafe, g_init, rd, 'PENLAB');
    rep.mse = dbg.mse;
    rep.solvertime = dbg.sol.solvertime;
end

fid = fopen(fullfile(outdir, 'abcds_report.json'), 'w');
fprintf(fid, '%s', jsonencode(rep));
fclose(fid);
if rep.ok
    fprintf('[demo] RESULT: PASS (%s)\n', rep.label);
    exit(0);
else
    fprintf('[demo] RESULT: FAIL (%s)\n', rep.label);
    exit(1);
end
