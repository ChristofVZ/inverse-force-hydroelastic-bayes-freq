% =========================================================================
% Pipeline 1 — Step 03a diagnostics
%
% File:
%   script_beam_model_03a_plot_mesh_and_fluid_modes_diagnostics.m
%
% Purpose:
%   Plot the production fluid mesh and each interpolated fluid mode generated
%   by script_beam_model_03a_generate_production_mesh_and_modes.py.
%
% Input:
%   data/01_beam_model/data_beam_model_03a_production_mesh_modes/
%       production_mesh_and_fluid_modes.mat
%
% Outputs:
%   data/01_beam_model/diagnostics/03a_fluid_modes/
%       00_original_mesh.png/.fig
%       mode##_fluid_mode.png/.fig
%
% Notes:
%   - This script only reads the saved mesh/mode MAT file.
%   - It does not call Capytaine and does not calculate hydro coefficients.
%   - Fluid modes are stored on mesh faces as [n_faces x 3 x n_modes].
%     For visualization, face modes are averaged to vertices for a deformed
%     surface plot, and the face vertical component is used as the color value.
% =========================================================================

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 03a diagnostics: plot mesh and fluid modes\n');
fprintf('============================================================\n');

%% Locate repository root

% The folder of THIS script (not the file active in the editor, which can
% belong to another copy of the project).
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
while true
    if isfile(fullfile(repo_root, '.project-root.txt'))
        break
    end

    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not locate repository root from: %s', start_dir);
    end

    repo_root = parent;
end

%% Input and output paths

data_beam = fullfile(repo_root, 'data', '01_beam_model');

in_file = fullfile( ...
    data_beam, ...
    'data_beam_model_04a_generate_mesh_and_interpolate_modes.mat');

if ~isfile(in_file)
    error(['Missing input file:\n  %s\n\n' ...
           'Run script_beam_model_03a_generate_production_mesh_and_modes.py first.'], in_file);
end

diag_dir = fullfile(repo_root, 'diagnostics', '01_beam_model', '04c_fluid_modes');
if ~isfolder(diag_dir)
    mkdir(diag_dir);
end

%% Load and validate

S = load(in_file);

required_fields = {'vertices', 'fluid_modes'};
for i = 1:numel(required_fields)
    if ~isfield(S, required_fields{i})
        error('Input MAT file is missing required field: %s', required_fields{i});
    end
end

V = double(S.vertices);

if isfield(S, 'faces_matlab')
    F = double(S.faces_matlab);
elseif isfield(S, 'faces')
    F = double(S.faces);
    if min(F(:)) == 0
        F = F + 1;
    end
else
    error('Input MAT file must contain faces_matlab or faces.');
end

fluid_modes = double(S.fluid_modes);
[n_faces, n_vec, n_modes] = size(fluid_modes);

if n_vec ~= 3
    error('Expected fluid_modes to have size [n_faces x 3 x n_modes]. Got [%d x %d x %d].', ...
        n_faces, n_vec, n_modes);
end

if size(F, 1) ~= n_faces
    error('Number of faces (%d) does not match fluid_modes faces (%d).', size(F, 1), n_faces);
end

mode_names = local_mode_names(S, n_modes);

fprintf('Loaded:\n  %s\n', in_file);
fprintf('Mesh: %d vertices, %d faces\n', size(V, 1), size(F, 1));
fprintf('Fluid modes: %d\n', n_modes);
fprintf('Diagnostics directory:\n  %s\n', diag_dir);

%% Plot original mesh

fig = figure('Visible', 'off', 'Color', 'w', 'Name', 'Original fluid mesh');
ax = axes(fig);
patch(ax, ...
    'Vertices', V, ...
    'Faces', F, ...
    'FaceColor', [0.80 0.85 0.90], ...
    'EdgeColor', [0.15 0.15 0.15], ...
    'LineWidth', 0.15);
axis(ax, 'equal');
grid(ax, 'on');
view(ax, 35, 20);
xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); zlabel(ax, 'z [m]');
title(ax, 'Original production fluid mesh', 'Interpreter', 'none');
camlight(ax, 'headlight');
lighting(ax, 'gouraud');

local_save_figure(fig, fullfile(diag_dir, '00_original_mesh'));
close(fig);

%% Pre-compute face centers for mode-vector quivers

if isfield(S, 'face_centers')
    C = double(S.face_centers);
else
    C = local_face_centers(V, F);
end

mesh_span = max(max(V, [], 1) - min(V, [], 1));
quiver_target_count = 1200;
quiver_step = max(1, ceil(n_faces / quiver_target_count));
qidx = 1:quiver_step:n_faces;

%% Plot each fluid mode

for imode = 1:n_modes
    mode_name = mode_names{imode};
    U_face = squeeze(fluid_modes(:, :, imode));

    U_vertex = local_face_vectors_to_vertices(F, U_face, size(V, 1));

    max_umag = max(vecnorm(U_vertex, 2, 2));
    if ~(isfinite(max_umag) && max_umag > 0)
        deformation_scale = 1.0;
    else
        deformation_scale = 0.08 * mesh_span / max_umag;
    end

    V_def = V + deformation_scale .* U_vertex;
    color_value = U_face(:, 3);  % vertical component on faces

    fig = figure('Visible', 'off', 'Color', 'w', 'Name', mode_name);
    ax = axes(fig);
    hold(ax, 'on');

    % Original mesh as a faint reference.
    patch(ax, ...
        'Vertices', V, ...
        'Faces', F, ...
        'FaceColor', [0.85 0.85 0.85], ...
        'FaceAlpha', 0.18, ...
        'EdgeColor', 'none');

    % Deformed visualized mode shape. Face color is the face vertical DOF.
    patch(ax, ...
        'Vertices', V_def, ...
        'Faces', F, ...
        'FaceVertexCData', color_value(:), ...
        'FaceColor', 'flat', ...
        'EdgeColor', 'none');

    % Sparse vector overlay at face centers.
    qscale = 0.05 * mesh_span / max(max(vecnorm(U_face, 2, 2)), eps);
    quiver3(ax, ...
        C(qidx, 1), C(qidx, 2), C(qidx, 3), ...
        qscale .* U_face(qidx, 1), ...
        qscale .* U_face(qidx, 2), ...
        qscale .* U_face(qidx, 3), ...
        0, 'k', 'LineWidth', 0.35);

    axis(ax, 'equal');
    grid(ax, 'on');
    view(ax, 35, 20);
    xlabel(ax, 'x [m]'); ylabel(ax, 'y [m]'); zlabel(ax, 'z [m]');
    title(ax, sprintf('%s fluid mode on production mesh', mode_name), 'Interpreter', 'none');

    cb = colorbar(ax);
    cb.Label.String = 'Face vertical mode component';

    camlight(ax, 'headlight');
    lighting(ax, 'gouraud');

    out_base = fullfile(diag_dir, sprintf('%s_fluid_mode', mode_name));
    local_save_figure(fig, out_base);
    close(fig);

    fprintf('Saved %s\n', out_base);
end

fprintf('\nDone. Wrote diagnostics to:\n  %s\n', diag_dir);

%% Local helper functions

function names = local_mode_names(S, n_modes)
    names = cell(1, n_modes);

    if isfield(S, 'mode_names')
        raw = S.mode_names;
        raw = cellstr(string(raw(:)));
        for i = 1:min(n_modes, numel(raw))
            s = strtrim(raw{i});
            if ~isempty(s)
                names{i} = s;
            end
        end
    end

    for i = 1:n_modes
        if isempty(names{i})
            names{i} = sprintf('mode%02d', i);
        end
    end
end

function C = local_face_centers(V, F)
    n_faces = size(F, 1);
    C = zeros(n_faces, 3);

    for i = 1:n_faces
        idx = F(i, :);
        idx = idx(isfinite(idx) & idx >= 1);
        idx = unique(idx, 'stable');
        C(i, :) = mean(V(idx, :), 1);
    end
end

function Uv = local_face_vectors_to_vertices(F, Uf, n_vertices)
    Uv = zeros(n_vertices, 3);
    counts = zeros(n_vertices, 1);

    for i = 1:size(F, 1)
        idx = F(i, :);
        idx = idx(isfinite(idx) & idx >= 1);
        idx = unique(idx, 'stable');

        for j = 1:numel(idx)
            v = idx(j);
            Uv(v, :) = Uv(v, :) + Uf(i, :);
            counts(v) = counts(v) + 1;
        end
    end

    used = counts > 0;
    Uv(used, :) = Uv(used, :) ./ counts(used);
end

function local_save_figure(fig, out_base)
    png_file = [out_base '.png'];
    fig_file = [out_base '.fig'];

    try
        exportgraphics(fig, png_file, 'Resolution', 200);
    catch
        print(fig, png_file, '-dpng', '-r200');
    end

    savefig(fig, fig_file);
end
