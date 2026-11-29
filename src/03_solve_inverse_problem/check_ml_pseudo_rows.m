% check_ml_pseudo_rows.m
%
% Does the likelihood rule (ML-E, ML-S) choose a different q when the
% heading pseudo-observations are removed from the likelihood?
%
% The filter treats the heading smoothing as pseudo-observations
% 0 = q^(-1/2) Dbeta x_k + v_k. Its profiled likelihood is therefore that of
% the data AND the pseudo-observations, p(b, 0 | q). The marginal likelihood
% of the data alone is p(b | q) = p(b, 0 | q) / p(0 | q). This script
% computes p(0 | q) with a second filter run that has only the heading rows
% (no data rows), subtracts it, and compares the q and the error chosen by
% the two versions of the rule, on the q grid of Script 03 refined by a
% golden-section search in the same way.
%
% Nothing is saved into the result files. Output: a table in the command
% window and check_ml_pseudo_rows.csv in the results folder.
%
% Run Scripts 01-03 first. Set 'pattern' to choose the records: the default
% takes the reference cases (Tp = 9 s, U = 0); '' takes every result file.

clearvars; clc;
which_results = 'results_paper';
pattern = 'Tp09_U000';          % '' for all files (slow)
n_golden = 12;                  % refinement steps, as cfg.noise_study.n_golden

%% Paths
r = pwd;
while ~isfile(fullfile(r, '.project-root.txt'))
    p = fileparts(r); if strcmp(p, r), error('Run this from inside the repo.'); end; r = p;
end
addpath(genpath(fullfile(r, 'src')));
d = fullfile(r, 'data', '03_solve_inverse_problem', which_results);
f = dir(fullfile(d, ['result_*' pattern '*.mat']));
fprintf('%d result files matching "%s"\n', numel(f), pattern);

%% Loop over the records
T = table('Size', [0 9], ...
    'VariableTypes', {'string', 'string', 'double', 'double', 'double', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'File', 'Weights', 'qOld', 'qNew', 'Log10Ratio', 'ErrOld', 'ErrNew', 'ErrBest', 'NHeadRows'});
t0 = tic;
for i = 1:numel(f)
    L = load(fullfile(d, f(i).name), 'result'); R = L.result;
    if ~isfield(R, 'noise_study') || ~isfield(R.noise_study, 'sbe_rw'), continue; end
    NS = R.noise_study.sbe_rw; E = R.solvers.sbe_rw.noise_study;
    if isfield(NS, 'band') && ~isequal(NS.band, [1 numel(R.inverse.bcell)])
        warning('%s: estimation band in use; skipped.', f(i).name); continue
    end
    Acell = R.inverse.Acell; bcell = R.inverse.bcell;
    Strue = double(R.truth.sdir_on_inverse_grid);
    su = prepare_sbe_rw_setup(Acell, bcell, Strue, R.case.solver.sbe_rw_a, R.solver_opts);
    if isempty(su.Dbeta), continue; end           % no heading rows: nothing to correct
    K = su.K; Nb = su.Nb; nk = cellfun(@numel, bcell(:)); v = NS.v(:);
    ss = su;
    for k = 1:K, ss.Rk_cell{k} = (v(k) / mean(v)) * eye(nk(k)); end
    % the same filter with the heading rows only (no data rows)
    s0 = su;
    for k = 1:K
        s0.Acell{k} = zeros(0, Nb); s0.bcell{k} = zeros(0, 1); s0.Rk_cell{k} = zeros(0);
    end
    A = R.absolute; St_abs = double(A.Strue); nt = max(norm(St_abs, 'fro'), eps);
    ferr = @(S) norm(map_encounter_to_absolute(max(real(S), 0), A.lines, A.a, A.omega) ...
        - St_abs, 'fro') / nt;
    qg = double(NS.q_grid(:));

    W = struct('equal', su, 'sampling', ss);
    for m = ["equal", "sampling"]
        st = W.(char(m));
        llo = @(q) local_ll(st, s0, q, false);    % as Script 03 (data + pseudo-rows)
        lln = @(q) local_ll(st, s0, q, true);     % data only
        go = arrayfun(llo, qg); gn = arrayfun(lln, qg);
        q_old = local_golden_max(llo, qg, go, n_golden);
        q_new = local_golden_max(lln, qg, gn, n_golden);
        e_old = ferr(local_run(st, q_old)); e_new = ferr(local_run(st, q_new));
        T(end+1, :) = {string(f(i).name), m, q_old, q_new, log10(q_new / q_old), ...
            e_old, e_new, E.(['best_' char(m)]).err, size(su.Dbeta, 1)}; %#ok<SAGROW>
        fprintf('[%d/%d] %-55s %-8s q old %.3g new %.3g (x%.2g) | err old %.3f new %.3f best %.3f (%.0f s)\n', ...
            i, numel(f), f(i).name, m, q_old, q_new, q_new / q_old, e_old, e_new, ...
            E.(['best_' char(m)]).err, toc(t0));
    end
end

%% Summary
if isempty(T), disp('No records checked.'); return; end
writetable(T, fullfile(d, 'check_ml_pseudo_rows.csv'));
for m = ["equal", "sampling"]
    X = T(T.Weights == m, :);
    if isempty(X), continue; end
    fprintf(['\nML-%s, %d records: |log10(q_new/q_old)| median %.2f, max %.2f; q changes by more ' ...
        'than a factor 2 in %d records.\n  error / best: old median %.2f (max %.2f), new median ' ...
        '%.2f (max %.2f)\n'], upper(extractBefore(m, 2)), height(X), median(abs(X.Log10Ratio)), ...
        max(abs(X.Log10Ratio)), sum(abs(X.Log10Ratio) > log10(2)), ...
        median(X.ErrOld ./ X.ErrBest), max(X.ErrOld ./ X.ErrBest), ...
        median(X.ErrNew ./ X.ErrBest), max(X.ErrNew ./ X.ErrBest));
end

%% Local functions
function ll = local_ll(st, s0, q, data_only)
    % profiled log-likelihood; data_only removes log p(0 | q) of the heading rows
    [~, ~, ~, pa] = run_sbe_directional_rw_precomputed(st, q, false);
    if any(~isfinite(pa(:))), ll = -Inf; return; end
    LD = sum(pa(:, 1)); NIS = sum(pa(:, 2)); M = sum(pa(:, 3));
    if data_only
        [~, ~, ~, p0] = run_sbe_directional_rw_precomputed(s0, q, false);
        if any(~isfinite(p0(:))), ll = -Inf; return; end
        LD = LD - sum(p0(:, 1)); NIS = NIS - sum(p0(:, 2)); M = M - sum(p0(:, 3));
    end
    s2 = NIS / M;
    if ~(s2 > 0), ll = -Inf; return; end
    ll = -0.5 * (LD + M * log(s2));
end

function S = local_run(st, q)
    [~, S] = run_sbe_directional_rw_precomputed(st, q, false);
end

function q = local_golden_max(fun, qg, g, n)
    % maximum on the grid, refined between its neighbours (log q)
    g(~isfinite(g)) = -Inf;
    [~, j] = max(g);
    a = log(qg(max(j - 1, 1))); b = log(qg(min(j + 1, numel(qg))));
    if a == b, q = qg(j); return; end
    phi = (sqrt(5) - 1) / 2;
    c = b - phi * (b - a); e = a + phi * (b - a);
    fc = fun(exp(c)); fe = fun(exp(e));
    for it = 1:n
        if fc > fe, b = e; e = c; fe = fc; c = b - phi * (b - a); fc = fun(exp(c));
        else,       a = c; c = e; fc = fe; e = a + phi * (b - a); fe = fun(exp(e));
        end
    end
    lq = [c, e, log(qg(j))]; fv = [fc, fe, g(j)];
    [~, ib] = max(fv); q = exp(lq(ib));
end
