% ==========================================================================
% Pipeline 1 — Step 11: dry and wet natural frequencies (verification and
% sensitivity to the inverse-model errors)
%
% File:
%   script_beam_model_11_natural_frequencies.m
%
% Purpose:
%   1. Dry natural frequencies: omega_n = sqrt(Kr_n / Mr_n) (in vacuo; the
%      rigid-body modes have zero dry frequency).
%   2. Wet natural frequencies, three independent ways, as a check:
%        coupled   omega^2 is the n-th eigenvalue of the pencil
%                  (Kr + Kh, Mr + Mh(omega)), with the full frequency-
%                  dependent added-mass matrix, solved self-consistently in
%                  omega (root of sqrt(lambda_n(omega)) - omega);
%        diagonal  the same with only the mode's own added mass Mh_nn(omega)
%                  and hydrostatic stiffness Kh_nn (no coupling);
%        FRF peak  frequency of the peak of |H_nn(omega)| of the full damped
%                  modal FRF, H = (-w^2 (Mr+Mh) + i w (Cr+Ch) + Kr + Kh)^-1,
%                  as used by the forward model.
%      The coupled value is the reference; the diagonal one shows the effect
%      of hydrodynamic coupling; the FRF peak confirms both against the
%      model that generates the data. Also: the damping ratio at the wet
%      frequency and how strongly each wet mode stays its own dry mode.
%   3. Sensitivity to the inverse-model errors of Script 02 (inverse):
%      added mass and flexural stiffness scaled by -10, -5, +5, +10 %:
%      change of the dry and wet frequencies; hydrodynamic damping scaled
%      by the same amounts: change of the damping ratio (the undamped
%      natural frequency does not depend on damping).
%
% Inputs (data/01_beam_model):
%   data_beam_model_02_fea_model.mat
%   data_beam_model_05_hydrodynamic_coefficients.mat
%   data_beam_model_07_hydrostatic_stiffness.mat
%
% Outputs:
%   data/01_beam_model/data_beam_model_11_natural_frequencies.mat
%   diagnostics/03_solve_inverse_problem/manuscript/tables/
%       S0_table_natural_frequencies.csv/.tex   dry, wet (3 ways), damping
%       S5_table_model_error_frequencies.csv/.tex  change per perturbation
%   diagnostics/01_beam_model/natural_frequencies_check.png
% ==========================================================================

clearvars; close all; clc;

%% Settings
levels = [-10 -5 5 10];          % % change, as the model-error grid of the inverse study
n_scan = 4000;                   % frequency points for the root bracket / FRF peak

%% Locate repository root
this_file = mfilename('fullpath');
if isempty(this_file)
    try
        this_file = matlab.desktop.editor.getActiveFilename;
    catch
        this_file = fullfile(pwd, 'unknown');
    end
end
start_dir = fileparts(this_file);
repo_root = start_dir;
while ~isfile(fullfile(repo_root, '.project-root.txt'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end
    repo_root = parent;
end
fprintf('Project root: %s\n', repo_root);

data_beam = fullfile(repo_root, 'data', '01_beam_model');
diag_dir = fullfile(repo_root, 'diagnostics', '01_beam_model');
table_dir = fullfile(repo_root, 'diagnostics', '03_solve_inverse_problem', 'manuscript', 'tables');
for d = {diag_dir, table_dir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end

%% Load the dry modal model, hydrodynamics and hydrostatics
S = load(fullfile(data_beam, 'data_beam_model_02_fea_model.mat'), 'fea');
Mr = double(S.fea.modal.Mr(:)); Cr = double(S.fea.modal.Cr(:)); Kr = double(S.fea.modal.Kr(:));
Phi = double(S.fea.modal.Phi);       % per node [w, theta] (free-free beam)

S = load(fullfile(data_beam, 'data_beam_model_05_hydrodynamic_coefficients.mat'), ...
    'hydrodynamic_coefficients');
hyd = S.hydrodynamic_coefficients;
w_h = double(local_first(hyd, {'omega', 'omega_struct', 'omega_rad_solve_grid'}));
w_h = w_h(:);
Mh = double(local_first(hyd, {'added_mass', 'Mh_struct'}));
Ch = double(local_first(hyd, {'radiation_damping', 'Ch_struct'}));
[Mh, Ch] = local_frequency_first(Mh, Ch, numel(w_h));
names = strings(0, 1);
if isfield(hyd, 'mode_names'), names = string(hyd.mode_names(:)); end

S = load(fullfile(data_beam, 'data_beam_model_07_hydrostatic_stiffness.mat'), ...
    'hydrostatic_stiffness');
Kh = double(local_first(S.hydrostatic_stiffness, {'stiffness', 'Kh', 'hydrostatic_stiffness'}));

Nm = min([numel(Mr), size(Mh, 2), size(Kh, 1)]);
Mr = Mr(1:Nm); Cr = Cr(1:Nm); Kr = Kr(1:Nm);
Mh = Mh(:, 1:Nm, 1:Nm); Ch = Ch(:, 1:Nm, 1:Nm); Kh = Kh(1:Nm, 1:Nm);
% names from the dry mode shapes (heave, pitch, n-node vertical bending)
names = local_mode_names(Phi(1:2:end, 1:Nm), sqrt(max(Kr, 0) ./ Mr));
fprintf('Modes: %d; hydrodynamic grid %.3f to %.3f rad/s (%d points)\n', ...
    Nm, w_h(1), w_h(end), numel(w_h));

%% Nominal: dry, wet (coupled, diagonal), FRF peak, damping ratio
nominal = local_frequencies(Mr, Cr, Kr, Kh, Mh, Ch, w_h, 1, 1, 1, n_scan);
T = table((1:Nm).', names, nominal.dry, nominal.wet, nominal.wet_diag, nominal.peak, ...
    nominal.zeta, nominal.own, nominal.extrapolated, ...
    'VariableNames', {'Mode', 'Name', 'Dry', 'Wet', 'WetDiagonal', 'FRFPeak', ...
    'DampingRatio', 'OwnShare', 'BeyondHydroGrid'});
disp(T);
writetable(T, fullfile(table_dir, 'S0_table_natural_frequencies.csv'));
local_write_frequency_tex(T, fullfile(table_dir, 'S0_table_natural_frequencies.tex'));

%% Sensitivity to the inverse-model errors (one parameter at a time)
pars = ["Ma", "EI", "Ch"];
rows = {};
for p = pars
    for lev = levels
        s = 1 + lev / 100;
        sa = 1; sk = 1; sc = 1;
        switch p
            case "Ma", sa = s;
            case "EI", sk = s;
            case "Ch", sc = s;
        end
        r = local_frequencies(Mr, Cr, Kr, Kh, Mh, Ch, w_h, sa, sk, sc, n_scan);
        for n = 1:Nm
            rows(end+1, :) = {p, lev, n, names(n), ...
                100 * (r.dry(n) / nominal.dry(n) - 1), ...
                100 * (r.wet(n) / nominal.wet(n) - 1), ...
                100 * (r.zeta(n) / nominal.zeta(n) - 1)}; %#ok<AGROW>
        end
    end
end
P = cell2table(rows, 'VariableNames', {'Parameter', 'LevelPct', 'Mode', 'Name', ...
    'DryChangePct', 'WetChangePct', 'DampingRatioChangePct'});
writetable(P, fullfile(table_dir, 'S5_table_model_error_frequencies.csv'));
local_write_sensitivity_tex(P, names, fullfile(table_dir, 'S5_table_model_error_frequencies.tex'));

%% Check figure: FRF diagonal with the three wet estimates
w_f = linspace(w_h(1), w_h(end), n_scan).';
Hd = local_frf_diag(Mr, Cr, Kr, Kh, Mh, Ch, w_h, w_f, 1, 1, 1);
fig = figure('Color', 'w', 'Position', [60 60 1100 650]);
tl = tiledlayout(fig, 2, ceil(Nm / 2), 'TileSpacing', 'compact', 'Padding', 'compact');
for n = 1:Nm
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    semilogy(ax, w_f, abs(Hd(:, n)), 'k-', 'LineWidth', 1.1);
    set(ax, 'YScale', 'log');
    if isfinite(nominal.wet(n)), xline(ax, nominal.wet(n), 'b-', 'LineWidth', 1.2); end
    if isfinite(nominal.wet_diag(n)), xline(ax, nominal.wet_diag(n), 'r--', 'LineWidth', 1.0); end
    if isfinite(nominal.dry(n)) && nominal.dry(n) > 0, xline(ax, nominal.dry(n), ':', 'Color', [0.4 0.4 0.4]); end
    title(ax, sprintf('%s: wet %.3f, diag %.3f, peak %.3f rad/s', names(n), ...
        nominal.wet(n), nominal.wet_diag(n), nominal.peak(n)), 'FontSize', 8);
    xlabel(ax, '\omega [rad/s]'); ylabel(ax, '|H_{nn}|');
    if isfinite(nominal.wet(n))
        xlim(ax, [max(w_f(1), 0.5 * nominal.wet(n)), min(w_f(end), 1.6 * max(nominal.wet(n), nominal.dry(n)))]);
    end
end
title(tl, 'FRF diagonal (black); wet coupled (blue), wet diagonal (red dashed), dry (dotted)');
exportgraphics(fig, fullfile(diag_dir, 'natural_frequencies_check.png'), 'Resolution', 150);

nf = struct('nominal', nominal, 'table', T, 'sensitivity', P, 'levels', levels, ...
    'omega_hydro', w_h, 'note', ['Wet coupled: self-consistent n-th eigenvalue of ' ...
    '(Kr+Kh, Mr+Mh(w)); diagonal: own added mass only; FRF peak: |H_nn| of the damped model.']);
save(fullfile(data_beam, 'data_beam_model_11_natural_frequencies.mat'), 'nf');
fprintf('\nWrote natural frequencies to %s and %s\n', table_dir, data_beam);

%% Local functions
function names = local_mode_names(W, wdry)
    % W: vertical displacement of each mode along the beam.
    Nm = size(W, 2); names = strings(Nm, 1);
    for n = 1:Nm
        w = W(:, n) / max(abs(W(:, n)));
        s = sign(w(abs(w) > 1e-3));
        nz = sum(s(1:end-1) ~= s(2:end));          % zero crossings = nodes
        if wdry(n) < 1e-2 * max(wdry)
            if nz == 0, names(n) = "heave"; else, names(n) = "pitch"; end
        else
            names(n) = sprintf('%d-node bending', nz);
        end
    end
end

function r = local_frequencies(Mr, Cr, Kr, Kh, Mh, Ch, w_h, sa, sk, sc, n_scan)
    % sa, sk, sc: scale of the added mass, the flexural stiffness and the
    % hydrodynamic damping (as the inverse-model errors of Script 03).
    Nm = numel(Mr);
    K = sk * diag(Kr) + Kh;
    M0 = diag(Mr);
    r.dry = sqrt(max(sk * Kr, 0) ./ Mr);
    w_s = linspace(w_h(1), w_h(end), n_scan).';
    lam = zeros(n_scan, Nm);
    for i = 1:n_scan
        A = local_interp(Mh, w_h, w_s(i));
        lam(i, :) = local_eig_by_mode(K, M0 + sa * (A + A.') / 2).';
    end
    r.wet = nan(Nm, 1); r.wet_diag = nan(Nm, 1); r.extrapolated = false(Nm, 1);
    r.own = nan(Nm, 1); r.zeta = nan(Nm, 1); r.peak = nan(Nm, 1);
    for n = 1:Nm
        % coupled: root of sqrt(lambda_n(w)) - w on the scan, refined
        g = sqrt(max(lam(:, n), 0)) - w_s;
        r.wet(n) = local_root(@(w) local_gcoupled(w, n, K, M0, Mh, w_h, sa), g, w_s);
        % diagonal: own added mass and hydrostatic stiffness only
        gd = @(w) sqrt(max(sk * Kr(n) + Kh(n, n), 0) / (Mr(n) + sa * local_interp1(Mh, w_h, w, n))) - w;
        r.wet_diag(n) = local_root(gd, arrayfun(gd, w_s), w_s);
        if ~isfinite(r.wet(n))
            % beyond the hydrodynamic grid: added mass at the last frequency
            A = local_interp(Mh, w_h, w_h(end));
            e = local_eig_by_mode(K, M0 + sa * (A + A.') / 2);
            r.wet(n) = sqrt(max(e(n), 0)); r.extrapolated(n) = true;
            r.wet_diag(n) = sqrt(max(sk * Kr(n) + Kh(n, n), 0) / (Mr(n) + sa * A(n, n)));
        end
        % mode shape at the wet frequency: share of the own dry mode
        A = local_interp(Mh, w_h, min(r.wet(n), w_h(end)));
        [~, own] = local_eig_by_mode(K, M0 + sa * (A + A.') / 2);
        r.own(n) = own(n);
        % damping ratio at the wet frequency (own terms)
        wn = r.wet(n);
        C = local_interp1(Ch, w_h, min(wn, w_h(end)), n);
        Mt = Mr(n) + sa * local_interp1(Mh, w_h, min(wn, w_h(end)), n);
        r.zeta(n) = (Cr(n) + sc * C) / (2 * wn * Mt);
        % FRF peak near the wet frequency (inside the hydrodynamic grid)
        if wn < w_h(end)
            wf = linspace(max(w_h(1), 0.6 * wn), min(w_h(end), 1.4 * wn), 800).';
            Hd = local_frf_diag(Mr, Cr, Kr, Kh, Mh, Ch, w_h, wf, sa, sk, sc);
            [~, k] = max(abs(Hd(:, n)));
            r.peak(n) = wf(k);
        end
    end
end

function g = local_gcoupled(w, n, K, M0, Mh, w_h, sa)
    A = local_interp(Mh, w_h, w);
    e = local_eig_by_mode(K, M0 + sa * (A + A.') / 2);
    g = sqrt(max(e(n), 0)) - w;
end

function [e, own] = local_eig_by_mode(K, M)
    % Eigenvalues of (K, M) assigned to the dry mode each eigenvector is
    % mostly made of (not by size), so that a wet mode keeps its name even
    % if its frequency drops below that of another mode. own(n): share of
    % dry mode n in its wet mode (M-weighted).
    [V, E] = eig((K + K.') / 2, (M + M.') / 2);
    lam = real(diag(E)); Nm = numel(lam);
    W = abs(V).^2 .* diag(M);            % contribution of each dry mode
    W = W ./ sum(W, 1);
    e = nan(Nm, 1); own = nan(Nm, 1); used = false(1, Nm);
    [~, ord] = sort(max(W, [], 1), 'descend');   % most distinct modes first
    for j = ord
        [~, n] = max(W(:, j) .* ~isfinite(e) + (-1) * isfinite(e));
        e(n) = lam(j); own(n) = W(n, j); used(j) = true;
    end
end

function x = local_root(f, gs, ws)
    % first sign change of g on the scan, refined with fzero
    x = NaN;
    k = find(gs(1:end-1) .* gs(2:end) <= 0, 1);
    if isempty(k), return; end
    x = fzero(f, [ws(k), ws(k+1)]);
end

function Hd = local_frf_diag(Mr, Cr, Kr, Kh, Mh, Ch, w_h, wf, sa, sk, sc)
    Nm = numel(Mr); Hd = zeros(numel(wf), Nm);
    for i = 1:numel(wf)
        w = wf(i);
        Z = -w^2 * (diag(Mr) + sa * local_interp(Mh, w_h, w)) ...
            + 1i * w * (diag(Cr) + sc * local_interp(Ch, w_h, w)) + sk * diag(Kr) + Kh;
        Hd(i, :) = diag(Z \ eye(Nm)).';
    end
end

function A = local_interp(X, w_h, w)
    % X: [Nw x Nm x Nm], linear in frequency, held constant outside the grid
    w = min(max(w, w_h(1)), w_h(end));
    k = find(w_h <= w, 1, 'last'); k = min(k, numel(w_h) - 1);
    t = (w - w_h(k)) / (w_h(k+1) - w_h(k));
    A = squeeze((1 - t) * X(k, :, :) + t * X(k+1, :, :));
end

function a = local_interp1(X, w_h, w, n)
    A = local_interp(X, w_h, w); a = A(n, n);
end

function v = local_first(s, names)
    for i = 1:numel(names)
        if isfield(s, names{i}), v = s.(names{i}); return; end
    end
    error('None of the fields %s found.', strjoin(names, ', '));
end

function [M, C] = local_frequency_first(M, C, Nw)
    % Bring [Nw x Nm x Nm] to the front whatever the stored order.
    if size(M, 1) ~= Nw
        d = find(size(M) == Nw, 1);
        o = [d, setdiff(1:3, d)];
        M = permute(M, o); C = permute(C, o);
    end
end

function local_write_frequency_tex(T, file)
    % Paper table: one measure of the natural frequency per state, dry and
    % wet (coupled eigenvalue with the full added-mass matrix). The other
    % measures (own added mass, FRF peak, own share) stay in the CSV.
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_beam_model_11_natural_frequencies.m\n');
    fprintf(fid, '\\begin{tabular}{@{}rl ccc@{}}\n\\toprule\n');
    fprintf(fid, ['Mode & & dry [rad/s] & wet [rad/s] & $\\zeta$ [\\%%] \\\\\n\\midrule\n']);
    for i = 1:height(T)
        x = '';
        if T.BeyondHydroGrid(i), x = '$^\\dagger$'; end
        fprintf(fid, '%d & %s & %s & %.3f%s & %.2f \\\\\n', T.Mode(i), ...
            strrep(char(T.Name(i)), '_', ' '), local_f(T.Dry(i)), T.Wet(i), x, ...
            100 * T.DampingRatio(i));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fprintf(fid, ['%% wet: frequency at which omega^2 is an eigenvalue of (Ks + Kh, Ms + Mh(omega)) ' ...
        'with the full added-mass matrix; zeta: damping ratio at the wet frequency; dagger: beyond ' ...
        'the hydrodynamic frequency grid (added mass at the last frequency)\n']);
end

function local_write_sensitivity_tex(P, names, file)
    % Change of the wet frequency for added mass and stiffness, and of the
    % damping ratio for damping, at -10 and +10 %.
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_beam_model_11_natural_frequencies.m\n');
    fprintf(fid, '\\begin{tabular}{@{}rl cc cc cc@{}}\n\\toprule\n');
    fprintf(fid, [' & & \\multicolumn{2}{c}{added mass} & \\multicolumn{2}{c}{stiffness} & ' ...
        '\\multicolumn{2}{c}{damping} \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\n' ...
        'Mode & & $-10\\,\\%%$ & $+10\\,\\%%$ & $-10\\,\\%%$ & $+10\\,\\%%$ & $-10\\,\\%%$ & ' ...
        '$+10\\,\\%%$ \\\\\n\\midrule\n']);
    for n = 1:numel(names)
        fprintf(fid, '%d & %s', n, strrep(char(names(n)), '_', '\_'));
        for p = ["Ma", "EI", "Ch"]
            for lev = [-10 10]
                m = P.Parameter == p & P.LevelPct == lev & P.Mode == n;
                if p == "Ch", v = P.DampingRatioChangePct(m); else, v = P.WetChangePct(m); end
                if abs(v) < 0.05, fprintf(fid, ' & 0.0'); else, fprintf(fid, ' & %+.1f', v); end
            end
        end
        fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fprintf(fid, ['%% added mass, stiffness: change of the wet natural frequency [%%]; damping: ' ...
        'change of the damping ratio [%%] (the undamped natural frequency does not change)\n']);
end

function s = local_f(x)
    if ~isfinite(x), s = '--'; elseif x == 0, s = '0'; else, s = sprintf('%.3f', x); end
end
