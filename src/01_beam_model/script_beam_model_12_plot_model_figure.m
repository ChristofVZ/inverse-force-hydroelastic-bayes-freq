% =========================================================================
% Pipeline 1 — Step 12: figure of the hydroelastic beam model (paper)
%
% File:
%   script_beam_model_12_plot_model_figure.m
%
% Purpose (reviewer: "show the actual beam model"):
%   Panels (b)-(d) of the beam-model figure, no titles (all wording in
%   the LaTeX caption); panel (a), the structural model, is drawn in TikZ
%   in S0_fig_beam_model.tex, above this image:
%     (b) vertical shape of the 2-node and 3-node bending modes, dry
%         (dashed) and wet (solid), with legend; the wet mode is the
%         eigenvector of (Kr + Kh, Mr + Mh(w_wet)), a combination of the
%         dry modes
%     (c) panel mesh of the wetted surface used by Capytaine
%     (d) the panel mesh deformed by the wet 2-node bending mode
%         (the dry fluid modes combined with the wet eigenvector)
%
% Inputs (all from earlier steps of Pipeline 1):
%   data/01_beam_model/data_beam_model_02_fea_model.mat
%   data/01_beam_model/data_beam_model_04a_generate_mesh_and_interpolate_modes.mat
%   data/01_beam_model/data_beam_model_05_hydrodynamic_coefficients.mat
%   data/01_beam_model/data_beam_model_07_hydrostatic_stiffness.mat
%   data/01_beam_model/data_beam_model_11_natural_frequencies.mat  (Step 11)
%
% Output:
%   diagnostics/03_solve_inverse_problem/manuscript/figures/
%       S0_fig_beam_model.pdf / .png
%
% Run order: after Step 11.
% =========================================================================

clearvars; close all; clc;

%% Locate repository root
this_file = mfilename('fullpath');
if isempty(this_file)
    try, this_file = matlab.desktop.editor.getActiveFilename; catch, this_file = fullfile(pwd, 'x'); end
end
repo_root = fileparts(this_file);
while ~isfile(fullfile(repo_root, '.project-root.txt'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root), error('Could not find project root.'); end
    repo_root = parent;
end
data_beam = fullfile(repo_root, 'data', '01_beam_model');
fig_dir = fullfile(repo_root, 'diagnostics', '03_solve_inverse_problem', 'manuscript', 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end

%% Load
S = load(fullfile(data_beam, 'data_beam_model_02_fea_model.mat'), 'fea'); fea = S.fea;
xn  = double(fea.xn(:));
Mr  = double(fea.modal.Mr(:)); Kr = double(fea.modal.Kr(:));
Phi = double(fea.modal.Phi);
Wdry = Phi(1:2:end, :);                       % vertical displacement per node

G = load(fullfile(data_beam, 'data_beam_model_04a_generate_mesh_and_interpolate_modes.mat'));
V = double(G.vertices);
if isfield(G, 'faces_matlab'), F = double(G.faces_matlab); else, F = double(G.faces) + 1; end
FM = double(G.fluid_modes);                   % [n_faces x 3 x n_fluid_modes]

S = load(fullfile(data_beam, 'data_beam_model_05_hydrodynamic_coefficients.mat'), ...
    'hydrodynamic_coefficients');
hyd = S.hydrodynamic_coefficients;
w_h = double(local_first(hyd, {'omega', 'omega_struct', 'omega_rad_solve_grid'})); w_h = w_h(:);
Mh = double(local_first(hyd, {'added_mass', 'Mh_struct'}));
if size(Mh, 1) ~= numel(w_h)
    d = find(size(Mh) == numel(w_h), 1); Mh = permute(Mh, [d, setdiff(1:3, d)]);
end
S = load(fullfile(data_beam, 'data_beam_model_07_hydrostatic_stiffness.mat'), 'hydrostatic_stiffness');
Kh = double(local_first(S.hydrostatic_stiffness, {'stiffness', 'Kh', 'hydrostatic_stiffness'}));
S = load(fullfile(data_beam, 'data_beam_model_11_natural_frequencies.mat'), 'nf');
nf = S.nf;

Nm = min([numel(Mr), size(Mh, 2), size(Kh, 1), size(FM, 3)]);
Mr = Mr(1:Nm); Kr = Kr(1:Nm); Kh = Kh(1:Nm, 1:Nm); Mh = Mh(:, 1:Nm, 1:Nm);
Wdry = Wdry(:, 1:Nm); FM = FM(:, :, 1:Nm);
names = string(nf.table.Name(1:Nm));
bend = find(contains(names, "bending"));
show = bend(1:min(2, numel(bend)));           % 2-node and 3-node bending

%% Wet mode shapes at the wet natural frequency (Step 11)
K = diag(Kr) + Kh;
vwet = zeros(Nm, numel(show));
for i = 1:numel(show)
    n = show(i);
    A = local_interp(Mh, w_h, min(nf.table.Wet(n), w_h(end)));
    [Vv, ~] = eig((K + K.') / 2, diag(Mr) + (A + A.') / 2);
    Wt = abs(Vv).^2 .* Mr; Wt = Wt ./ sum(Wt, 1);
    [~, j] = max(Wt(n, :));                   % wet mode made mostly of dry mode n
    v = Vv(:, j); v = v / v(n);               % same sign and scale as the dry mode
    vwet(:, i) = v;
    fprintf('%s: wet %.3f rad/s, share of own dry mode %.0f %%\n', names(n), ...
        nf.table.Wet(n), 100 * Wt(n, j));
end

%% Figures: (b) mode shapes and (c) panel mesh, as two separate files
% REVISION 22: panel (a) is drawn in LaTeX (S0_fig_beam_model.tex); the old
% panel (d) (deformed mesh) is dropped. (b) is a small vector PDF; (c) is a
% raster image, because the vector mesh (one patch per panel) made a 22 MB
% PDF. Sizes are the printed sizes (0.62 and 0.36 of a 16 cm text width).
zx = 4;                                    % vertical exaggeration of (c)
fs = 8;                                    % font size at print size

% (b) dry and wet mode shapes along the beam
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 9.9 4.6]);
ax = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
cols = [0 0 0; 0.55 0.55 0.55];
h = gobjects(0);
for i = 1:numel(show)
    n = show(i);
    wd = Wdry(:, n); s = max(abs(wd));
    ww = Wdry * vwet(:, i);
    plot(ax, xn, wd / s, '--', 'Color', cols(i, :), 'LineWidth', 1.0, 'HandleVisibility', 'off');
    h(end+1) = plot(ax, xn, ww / s, '-', 'Color', cols(i, :), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('%s, wet', names(n))); %#ok<AGROW>
end
h(end+1) = plot(ax, NaN, NaN, 'k--', 'LineWidth', 1.0, 'DisplayName', 'dry');
lg = legend(ax, h, 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off');
lg.ItemTokenSize = [14 8];
xlabel(ax, '$x$ [m]', 'Interpreter', 'latex');
ylabel(ax, 'normalised displacement [-]');
xlim(ax, [xn(1) xn(end)]); ylim(ax, [-1.2 1.6]);
xticks(ax, -100:50:100); yticks(ax, -1:0.5:1);
local_panel(ax, 'b', false);
set(findall(fig, '-property', 'FontSize'), 'FontSize', fs);
exportgraphics(fig, fullfile(fig_dir, 'S0_fig_beam_modes.pdf'), 'ContentType', 'vector');

% (c) panel mesh
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 5.8 3.4]);
ax = axes(fig);
patch(ax, 'Vertices', V, 'Faces', F, 'FaceColor', [0.85 0.88 0.92], ...
    'EdgeColor', [0.25 0.25 0.25], 'LineWidth', 0.1);
local_mesh_axes(ax, V, zx);
xticks(ax, -100:50:100);
local_panel(ax, 'c', true);
set(findall(fig, '-property', 'FontSize'), 'FontSize', fs);
exportgraphics(fig, fullfile(fig_dir, 'S0_fig_beam_mesh.png'), 'Resolution', 600);
fprintf('Wrote S0_fig_beam_modes.pdf and S0_fig_beam_mesh.png in %s\n', fig_dir);
fprintf('Number of panels of the wetted surface: %d\n', size(F, 1));

%% Local functions
function local_panel(ax, s, is3d)
    % Panel letter outside the axes for 3-D views, so it never covers the mesh.
    if is3d
        text(ax, 0, 1.02, ['(' s ')'], 'Units', 'normalized', 'VerticalAlignment', 'bottom', ...
            'FontWeight', 'bold', 'FontSize', 9);
    else
        text(ax, 0.01, 0.98, ['(' s ')'], 'Units', 'normalized', 'VerticalAlignment', 'top', ...
            'FontWeight', 'bold', 'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 1);
    end
end

function local_mesh_axes(ax, P, zx)
    % Horizontal scales equal, vertical exaggerated zx times; a low view
    % from the side so that the long thin hull fills the tile; few ticks.
    daspect(ax, [1 1 1 / zx]); view(ax, 15, 18); axis(ax, 'tight');
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); zlabel(ax, 'z [m]');
    xt = linspace(min(P(:,1)), max(P(:,1)), 5); xticks(ax, round(xt / 10) * 10);
    zr = [min(P(:,3)) max(P(:,3))];
    zticks(ax, unique(round([zr(1) 0 zr(2)])));
    yticks(ax, unique(round([min(P(:,2)) 0 max(P(:,2))])));
end

function Uv = local_face_to_vertex(F, Uf, nv)
    Uv = zeros(nv, 3); cnt = zeros(nv, 1);
    for c = 1:size(F, 2)
        idx = F(:, c); ok = isfinite(idx) & idx > 0;
        Uv = Uv + accumarray([repmat(idx(ok), 3, 1), kron((1:3).', ones(sum(ok), 1))], ...
            reshape(Uf(ok, :), [], 1), [nv 3]);
        cnt = cnt + accumarray(idx(ok), 1, [nv 1]);
    end
    Uv = Uv ./ max(cnt, 1);
end

function A = local_interp(X, w_h, w)
    w = min(max(w, w_h(1)), w_h(end));
    k = find(w_h <= w, 1, 'last'); k = min(k, numel(w_h) - 1);
    t = (w - w_h(k)) / (w_h(k+1) - w_h(k));
    A = squeeze((1 - t) * X(k, :, :) + t * X(k+1, :, :));
end

function v = local_first(s, names)
    for i = 1:numel(names)
        if isfield(s, names{i}), v = s.(names{i}); return; end
    end
    error('None of the fields %s found.', strjoin(names, ', '));
end
