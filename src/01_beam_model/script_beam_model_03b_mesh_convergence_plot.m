% ==========================================================================
% Pipeline 1 — Step 03b
%
% File:
%   script_beam_model_03b_mesh_convergence_plot.m
%
% Purpose:
%   Paper figures and a summary table for the mesh-convergence study of
%   Script 03a.
%
%   Figure 1 (paper): mesh convergence. Maximum relative error of the
%       diagonal added mass and radiation damping versus number of panels,
%       one line per mode, relative to the finest mesh.
%   Figure 2 (paper): computational cost. Time per frequency (all modes;
%       first mode = building the BEM matrices) and peak memory versus number
%       of panels, with fitted power laws.
%   Figure 3 (diagnostic): coefficients versus frequency, per mode.
%   Table (CSV): one row per mesh with panels, errors per mode, time, memory.
%
% Style: fcn_set_pub_defaults / fcn_my_palette (same as the other figures).
% Error definition (unchanged): for each mode,
%   max over omega of |X_mesh(omega) - X_ref(omega)| / max over omega |X_ref|,
% with the finest (last) mesh as reference.
%
% Input:
%   data/01_beam_model/data_beam_model_03a_mesh_convergence_study.mat
%   data/01_beam_model/data_beam_model_03c_selected_mesh.mat   (optional)
%
% Output (diagnostics/01_beam_model/03b_mesh_convergence_plot/):
%   fig_mesh_convergence.pdf/.png
%   fig_mesh_cost.pdf/.png
%   diag_coefficients_vs_omega_<mode>.png
%   table_mesh_convergence.csv
% ==========================================================================

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 03b: mesh-convergence figures\n');
fprintf('============================================================\n');

%% Locate repository root, paths, style
try
    start_dir = fileparts(matlab.desktop.editor.getActiveFilename);
catch
    start_dir = pwd;
end
repo_root = start_dir;
while ~isfile(fullfile(repo_root, '.project-root.txt'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end
    repo_root = parent;
end

addpath(fullfile(repo_root, 'src', '01_beam_model', 'utils'));
data_beam = fullfile(repo_root, 'data', '01_beam_model');
fig_dir = fullfile(repo_root, 'diagnostics', '01_beam_model', '03b_mesh_convergence_plot');
if ~isfolder(fig_dir), mkdir(fig_dir); end

fcn_set_pub_defaults();
P = fcn_my_palette();

% Mode names as in the paper (Table 1).
mode_label_all = ["Pitch", "Heave", "2nVB", "3nVB", "4nVB", "5nVB", "6nVB", "7nVB"];

fig_width_cm = 30;
fig_height_cm = 11;

%% Load Script 03a results
in_mat = fullfile(data_beam, 'data_beam_model_03a_mesh_convergence_study.mat');
if ~isfile(in_mat)
    error('Missing Script 03a output: %s', in_mat);
end
S = load(in_mat, 'convergence');
C = S.convergence;

omega = double(C.omega(:));
res = double(C.resolutions);
if isvector(res), res = reshape(res, 1, []); end
n_mesh = size(res, 1);
mode_idx = double(C.mode_indices(:)).';
n_mode = numel(mode_idx);
A = local_3d(double(C.added_mass_diagonal), n_mesh, numel(omega), n_mode);
B = local_3d(double(C.radiation_damping_diagonal), n_mesh, numel(omega), n_mode);

has_timing = isfield(C, 'n_faces') && isfield(C, 'time_per_frequency_s');
if has_timing
    n_faces = double(C.n_faces(:));
    t_freq = reshape(double(C.time_per_frequency_s), n_mesh, []);
    t_first = reshape(double(C.time_first_mode_s), n_mesh, []);
    peak_gb = double(C.peak_memory_gb(:));
else
    warning(['No timing fields: this file comes from the original Script 03a. ' ...
             'Rerun the updated Script 03a for the cost figure.']);
    n_faces = nan(n_mesh, 1);
end

mode_labels = strings(1, n_mode);
for im = 1:n_mode
    if mode_idx(im) <= numel(mode_label_all)
        mode_labels(im) = sprintf('Mode %d (%s)', mode_idx(im), mode_label_all(mode_idx(im)));
    else
        mode_labels(im) = sprintf('Mode %d', mode_idx(im));
    end
end

mesh_labels = strings(n_mesh, 1);
for ic = 1:n_mesh
    mesh_labels(ic) = sprintf('[%d %d %d]', res(ic,1), res(ic,2), res(ic,3));
end

% Production mesh (Script 03c), if recorded.
prod_res = [];
sel_mat = fullfile(data_beam, 'data_beam_model_03c_selected_mesh.mat');
if isfile(sel_mat)
    T = load(sel_mat, 'selected');
    prod_res = double(T.selected.resolution(:)).';
end
i_prod = [];
if ~isempty(prod_res)
    i_prod = find(all(res == prod_res, 2), 1);
end

%% Relative errors versus the finest (last) mesh
ref = n_mesh;
errA = zeros(n_mesh, n_mode);
errB = zeros(n_mesh, n_mode);
for im = 1:n_mode
    Aref = squeeze(A(ref, :, im));
    Bref = squeeze(B(ref, :, im));
    for ic = 1:n_mesh
        errA(ic, im) = max(abs(squeeze(A(ic, :, im)) - Aref)) / max(max(abs(Aref)), eps);
        errB(ic, im) = max(abs(squeeze(B(ic, :, im)) - Bref)) / max(max(abs(Bref)), eps);
    end
end

%% x-axis: number of panels if known, else mesh index
if all(isfinite(n_faces))
    xval = n_faces;
    xlab = 'Number of panels';
else
    xval = (1:n_mesh).';
    xlab = 'Mesh';
end
cmp = 1:n_mesh-1;     % meshes compared with the reference

%% Figure 1 — convergence (paper)
fig1 = figure('Units', 'centimeters', 'Position', [2 2 fig_width_cm fig_height_cm]);
tl = tiledlayout(fig1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
titles = ["Added mass", "Radiation damping"];
errs = {errA, errB};
for it = 1:2
    ax = nexttile(tl);
    hold(ax, 'on');
    E = errs{it};
    for im = 1:n_mode
        c = P.rgb(mod(im-1, size(P.rgb,1)) + 1, :);
        plot(ax, xval(cmp), 100*max(E(cmp, im), 1e-6), '-o', 'Color', c, ...
            'MarkerFaceColor', c, 'DisplayName', mode_labels(im));
    end
    if ~isempty(i_prod) && i_prod < n_mesh
        xline(ax, xval(i_prod), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
            'HandleVisibility', 'off');
        text(ax, xval(i_prod), 100*max([E(cmp,:)], [], 'all'), '  selected', ...
            'VerticalAlignment', 'top', 'Color', [0.4 0.4 0.4]);
    end
    set(ax, 'YScale', 'log');
    if strcmp(xlab, 'Number of panels'), set(ax, 'XScale', 'log'); end
    xlabel(ax, xlab);
    ylabel(ax, 'Max. relative error [\%]');
    title(ax, titles(it));
    if it == 2
        legend(ax, 'Location', 'northeast');
    end
    xticks(ax, xval(cmp));
    xticklabels(ax, compose('%d', round(xval(cmp))));
end
local_save(fig1, fullfile(fig_dir, 'fig_mesh_convergence'));

%% Figure 2 — computational cost (paper)
if has_timing && all(isfinite(n_faces))
    tmean = mean(t_freq, 2, 'omitnan');
    tfirst = mean(t_first, 2, 'omitnan');
    fig2 = figure('Units', 'centimeters', 'Position', [2 2 fig_width_cm fig_height_cm]);
    tl = tiledlayout(fig2, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(tl); hold(ax, 'on');
    plot(ax, n_faces, tmean, '-o', 'Color', P.rgb(1,:), 'MarkerFaceColor', P.rgb(1,:), ...
        'DisplayName', sprintf('All %d modes', n_mode));
    plot(ax, n_faces, tfirst, '--s', 'Color', P.rgb(2,:), 'MarkerFaceColor', P.rgb(2,:), ...
        'DisplayName', 'First mode (incl. matrix build)');
    [p_t, c_t] = local_powerfit(n_faces, tmean);
    nn = logspace(log10(min(n_faces)), log10(max(n_faces)), 50);
    plot(ax, nn, c_t * nn.^p_t, ':', 'Color', [0.5 0.5 0.5], ...
        'DisplayName', sprintf('Fit $\\propto N^{%.2f}$', p_t));
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'Number of panels $N$'); ylabel(ax, 'Time per frequency [s]');
    title(ax, 'Run time'); legend(ax, 'Location', 'northwest');
    xticks(ax, n_faces); xticklabels(ax, compose('%d', round(n_faces)));

    ax = nexttile(tl); hold(ax, 'on');
    if all(isfinite(peak_gb))
        plot(ax, n_faces, peak_gb, '-o', 'Color', P.rgb(6,:), 'MarkerFaceColor', P.rgb(6,:), ...
            'DisplayName', 'Peak memory');
        [p_m, c_m] = local_powerfit(n_faces, peak_gb);
        plot(ax, nn, c_m * nn.^p_m, ':', 'Color', [0.5 0.5 0.5], ...
            'DisplayName', sprintf('Fit $\\propto N^{%.2f}$', p_m));
        set(ax, 'XScale', 'log', 'YScale', 'log');
        ylabel(ax, 'Peak memory [GB]');
        legend(ax, 'Location', 'northwest');
    else
        text(ax, 0.5, 0.5, 'Peak memory not recorded (install psutil)', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
    end
    xlabel(ax, 'Number of panels $N$'); title(ax, 'Memory');
    xticks(ax, n_faces); xticklabels(ax, compose('%d', round(n_faces)));
    local_save(fig2, fullfile(fig_dir, 'fig_mesh_cost'));
end

%% Figure 3 — coefficients versus frequency (diagnostic)
for im = 1:n_mode
    fig = figure('Units', 'centimeters', 'Position', [2 2 fig_width_cm fig_height_cm]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    data = {A, B}; ylabs = ["Added mass", "Radiation damping"];
    for it = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        for ic = 1:n_mesh
            c = P.rgb(mod(ic-1, size(P.rgb,1)) + 1, :);
            plot(ax, omega, squeeze(data{it}(ic, :, im)), '-o', 'Color', c, ...
                'MarkerFaceColor', c, 'DisplayName', mesh_labels(ic));
        end
        xlabel(ax, '$\omega$ [rad/s]'); ylabel(ax, ylabs(it));
        title(ax, mode_labels(im));
        if it == 2, legend(ax, 'Location', 'best'); end
    end
    exportgraphics(fig, fullfile(fig_dir, sprintf('diag_coefficients_vs_omega_mode%02d.png', mode_idx(im))), ...
        'Resolution', 200);
    close(fig);
end

%% Summary table
Tbl = table(mesh_labels, n_faces, 'VariableNames', {'Resolution', 'Panels'});
for im = 1:n_mode
    Tbl.(sprintf('MaxErrAddedMass_mode%02d_pct', mode_idx(im))) = 100*errA(:, im);
    Tbl.(sprintf('MaxErrDamping_mode%02d_pct', mode_idx(im))) = 100*errB(:, im);
end
if has_timing
    Tbl.TimePerFrequency_s = mean(t_freq, 2, 'omitnan');
    Tbl.TimeFirstMode_s = mean(t_first, 2, 'omitnan');
    Tbl.PeakMemory_GB = peak_gb;
end
writetable(Tbl, fullfile(fig_dir, 'table_mesh_convergence.csv'));
disp(Tbl);
fprintf('Figures and table written to:\n  %s\n', fig_dir);

%% Local helpers
function X = local_3d(X, n_mesh, n_omega, n_mode)
    % Restore [mesh x omega x mode] after MAT-file squeezing.
    X = reshape(X, n_mesh, n_omega, n_mode);
end

function [p, c] = local_powerfit(x, y)
    ok = isfinite(x) & isfinite(y) & x > 0 & y > 0;
    if nnz(ok) < 2
        p = NaN; c = NaN; return;
    end
    q = polyfit(log(x(ok)), log(y(ok)), 1);
    p = q(1); c = exp(q(2));
end

function local_save(fig, base)
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
end
