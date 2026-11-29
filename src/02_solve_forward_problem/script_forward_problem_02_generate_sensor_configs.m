% ==========================================================================
% Forward Problem (FP) — Step 02
%
% File:     script_forward_problem_02_generate_sensor_configs.m
% Purpose:  Generate sensor configurations from FP01 recipes.
%
% Inputs:
%   data/02_solve_forward_problem/data_forward_problem_01_settings_<tag>.mat
%   Pipeline 1 reference forward operator from paths.forward_operator_reference_file
%
% Outputs:
%   data/02_solve_forward_problem/data_forward_problem_02_sensor_configs_<tag>.mat
%
% Notes:
%   - This script only selects candidate acceleration/strain sensor locations.
%   - It does not compute response spectra.
%   - It is intentionally independent of speed and sea state except for using
%     one reference forward operator to access Phi_disp/Phi_strain.
% ==========================================================================

clearvars; close all; clc;

tag = "default";

fprintf('============================================================\n');
fprintf('FP02: generate sensor configurations\n');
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
marker = '.project-root.txt';
while true
    if isfile(fullfile(repo_root, marker))
        break;
    end
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error("Repository root not found. Expected '%s' in a parent folder.", marker);
    end
    repo_root = parent;
end

%% Optional utility path
utils_dir = fullfile(repo_root, 'src', '02_solve_forward_problem', 'utils');
added_paths = {};
if isfolder(utils_dir)
    addpath(utils_dir);
    added_paths{end+1} = utils_dir; %#ok<SAGROW>
end
cleanup_paths = onCleanup(@() local_cleanup_paths(added_paths));

%% Load FP01 settings
settings_file = fullfile(repo_root, 'data', '02_solve_forward_problem', ...
    "data_forward_problem_01_settings_" + tag + ".mat");

if ~isfile(settings_file)
    error('Missing FP01 settings file:\n  %s\nRun script_forward_problem_01_define_settings.m first.', settings_file);
end

Sset = load(settings_file, 'settings', 'paths');
if ~isfield(Sset, 'settings') || ~isstruct(Sset.settings)
    error('Expected struct settings in: %s', settings_file);
end
if ~isfield(Sset, 'paths') || ~isstruct(Sset.paths)
    error('Expected struct paths in: %s', settings_file);
end

settings = Sset.settings;
paths = Sset.paths;

if string(settings.tag) ~= string(tag)
    error("Tag mismatch: requested tag='%s', settings.tag='%s'.", tag, string(settings.tag));
end

%% Load reference forward operator
if ~isfield(paths, 'forward_operator_reference_file') || ~isfile(paths.forward_operator_reference_file)
    error('Missing reference forward operator from FP01 paths:\n  %s', paths.forward_operator_reference_file);
end

Sfor = load(paths.forward_operator_reference_file, 'forward');
if ~isfield(Sfor, 'forward') || ~isstruct(Sfor.forward)
    error('Reference forward operator must contain struct forward:\n  %s', paths.forward_operator_reference_file);
end
forward = Sfor.forward;

required_forward_fields = {'Phi_disp', 'Phi_strain'};
for i = 1:numel(required_forward_fields)
    if ~isfield(forward, required_forward_fields{i})
        error('forward is missing required field: %s', required_forward_fields{i});
    end
end

Phi_disp = double(forward.Phi_disp);
Phi_strain = double(forward.Phi_strain);

Ndisp = size(Phi_disp, 1);
Ne = size(Phi_strain, 1);
Nm = size(Phi_disp, 2);

if size(Phi_strain, 2) ~= Nm
    error('Phi_disp and Phi_strain have inconsistent modal dimensions.');
end

if isfield(forward, 'xn') && numel(forward.xn) == Ndisp
    xn = double(forward.xn(:));
else
    xn = (1:Ndisp).';
end

if isfield(forward, 'x_elem') && numel(forward.x_elem) == Ne
    x_elem = double(forward.x_elem(:));
else
    x_elem = (1:Ne).';
end

fprintf('Reference forward operator:\n  %s\n', paths.forward_operator_reference_file);
fprintf('Available bases: Ndisp=%d, Nstrain=%d, Nm=%d\n', Ndisp, Ne, Nm);

%% Normalize mode-shape bases for sensor placement only
Phi_disp_n = local_normalize_columns(Phi_disp);
Phi_strain_n = local_normalize_columns(Phi_strain);

%% Generate sensor configurations
recipes = settings.sensor_recipes;
if isempty(recipes)
    error('settings.sensor_recipes is empty.');
end

nCfg = numel(recipes);
sensor_configs = repmat(local_empty_config(), nCfg, 1);

for icfg = 1:nCfg
    recipe = recipes(icfg);
    cfg_name = string(recipe.name);

    if isfield(recipe, 'mode_keep') && ~isempty(recipe.mode_keep)
        mode_keep = double(recipe.mode_keep(:).');
    elseif isfield(recipe, 'm_keep') && ~isempty(recipe.m_keep)
        mode_keep = 1:double(recipe.m_keep);
    else
        mode_keep = 1:settings.modes.m_default;
    end

    mode_keep = unique(mode_keep, 'stable');
    if isempty(mode_keep) || any(mode_keep < 1) || any(mode_keep > Nm)
        error("Recipe '%s' requests invalid modes. Nm=%d, mode_keep=%s", ...
            cfg_name, Nm, mat2str(mode_keep));
    end

    placement_strategy = "avoid_nodes";
    if isfield(recipe, 'params') && isfield(recipe.params, 'placement_strategy')
        placement_strategy = string(recipe.params.placement_strategy);
    end

    n_acc = 0;
    n_strain = 0;
    if isfield(recipe, 'params') && isfield(recipe.params, 'n_acc')
        n_acc = double(recipe.params.n_acc);
    end
    if isfield(recipe, 'params') && isfield(recipe.params, 'n_strain')
        n_strain = double(recipe.params.n_strain);
    end

    acc_dofs = local_select_dofs(Phi_disp_n(:, mode_keep), xn, n_acc, placement_strategy, 'acceleration');
    strain_dofs = local_select_dofs(Phi_strain_n(:, mode_keep), x_elem, n_strain, placement_strategy, 'strain');

    Sa = eye(Ndisp);
    Sa = Sa(acc_dofs, :);

    Ss = eye(Ne);
    Ss = Ss(strain_dofs, :);

    % Full measurement vector convention used by FP03:
    %   y_full = [acceleration_nodes; strain_elements]
    Ssel = [Sa, zeros(size(Sa, 1), Ne); ...
            zeros(size(Ss, 1), Ndisp), Ss];

    cfg = local_empty_config();
    cfg.name = cfg_name;
    cfg.type = string(recipe.type);
    cfg.acc_dofs = acc_dofs(:).';
    cfg.strain_dofs = strain_dofs(:).';
    cfg.S = Ssel;
    cfg.m_keep = numel(mode_keep);
    cfg.mode_keep = mode_keep;
    cfg.placement_strategy = placement_strategy;
    cfg.Nacc = numel(acc_dofs);
    cfg.Nstrain = numel(strain_dofs);
    cfg.Ny = size(Ssel, 1);
    cfg.Ny_full = Ndisp + Ne;
    cfg.scores = local_compute_scores(Phi_disp_n, Phi_strain_n, acc_dofs, strain_dofs, mode_keep);

    sensor_configs(icfg) = cfg;

    fprintf('Config %-32s: Nacc=%2d, Nstrain=%2d, modes=%s\n', ...
        cfg_name, cfg.Nacc, cfg.Nstrain, mat2str(mode_keep));
end

%% Save
out_file = fullfile(paths.data_fp_root, sprintf('data_forward_problem_02_sensor_configs_%s.mat', tag));
if isfile(out_file), delete(out_file); end

metadata = struct();
metadata.description = "Forward Problem sensor configurations generated from FP01 recipes.";
metadata.reference_forward_operator_file = paths.forward_operator_reference_file;
metadata.settings_file = settings_file;
metadata.measurement_vector_convention = "y_full = [accelerations_at_all_nodes; strains_at_all_elements]";
metadata.created_utc = datestr(datetime('now','TimeZone','UTC'), 'yyyy-mm-ddTHH:MM:SSZ');

save(out_file, 'sensor_configs', 'recipes', 'metadata', 'settings_file', '-v7.3');

fprintf('\nFP02 complete. Saved:\n  %s\n', out_file);

%% Local helpers
function cfg = local_empty_config()
    cfg = struct();
    cfg.name = "";
    cfg.type = "";
    cfg.acc_dofs = [];
    cfg.strain_dofs = [];
    cfg.S = [];
    cfg.m_keep = [];
    cfg.mode_keep = [];
    cfg.placement_strategy = "";
    cfg.Nacc = 0;
    cfg.Nstrain = 0;
    cfg.Ny = 0;
    cfg.Ny_full = 0;
    cfg.scores = struct();
end

function Xn = local_normalize_columns(X)
    Xn = double(X);
    for j = 1:size(Xn, 2)
        s = max(abs(Xn(:, j)));
        if ~(isfinite(s) && s > 0)
            s = 1;
        end
        Xn(:, j) = Xn(:, j) ./ s;
    end
end

function dofs = local_select_dofs(Phi_basis, x, n_select, strategy, label)
    if n_select <= 0
        dofs = [];
        return;
    end

    n_available = size(Phi_basis, 1);
    if n_select > n_available
        error('Requested %d %s sensors, but only %d candidate locations exist.', ...
            n_select, label, n_available);
    end

    switch lower(char(strategy))
        case 'avoid_nodes'
            if exist('fcn_sensor_placement_avoid_nodes', 'file') == 2
                dofs = fcn_sensor_placement_avoid_nodes(Phi_basis, x(:), n_select, []);
            else
                % Deterministic fallback: avoid exact endpoints if possible.
                if n_available > 2 && n_select <= n_available - 2
                    candidates = 2:(n_available - 1);
                    idx = round(linspace(1, numel(candidates), n_select));
                    dofs = candidates(idx);
                else
                    dofs = round(linspace(1, n_available, n_select));
                end
            end

        case {'uniform', 'even'}
            dofs = round(linspace(1, n_available, n_select));

        otherwise
            error("Unsupported placement strategy '%s' for %s sensors.", strategy, label);
    end

    dofs = unique(round(dofs(:).'), 'stable');
    if numel(dofs) ~= n_select
        dofs = local_fill_missing_dofs(dofs, n_available, n_select);
    end
    if any(dofs < 1) || any(dofs > n_available)
        error('Selected %s dofs out of bounds: %s', label, mat2str(dofs));
    end
end

function dofs = local_fill_missing_dofs(dofs, n_available, n_select)
    all_dofs = 1:n_available;
    missing = setdiff(all_dofs, dofs, 'stable');
    while numel(dofs) < n_select && ~isempty(missing)
        dofs(end+1) = missing(1); %#ok<AGROW>
        missing(1) = [];
    end
    dofs = sort(dofs);
end

function scores = local_compute_scores(Phi_disp_n, Phi_strain_n, acc_dofs, strain_dofs, mode_keep)
    scores = struct();

    if ~isempty(acc_dofs)
        A = Phi_disp_n(acc_dofs, mode_keep);
        scores.rank_acc = rank(A);
        scores.cond_acc = cond(A);
        scores.mac_max_acc = local_mac_max(A);
    else
        scores.rank_acc = NaN;
        scores.cond_acc = NaN;
        scores.mac_max_acc = NaN;
    end

    if ~isempty(strain_dofs)
        B = Phi_strain_n(strain_dofs, mode_keep);
        scores.rank_strain = rank(B);
        scores.cond_strain = cond(B);
        scores.mac_max_strain = local_mac_max(B);
    else
        scores.rank_strain = NaN;
        scores.cond_strain = NaN;
        scores.mac_max_strain = NaN;
    end
end

function mac_max = local_mac_max(A)
    if isempty(A) || size(A, 2) < 2
        mac_max = NaN;
        return;
    end

    if exist('fcn_mac', 'file') == 2
        MAC = fcn_mac(A);
    else
        G = abs(A' * A).^2;
        d = real(diag(A' * A));
        denom = d * d.';
        MAC = G ./ max(denom, eps);
    end

    mask = ~eye(size(MAC));
    vals = MAC(mask);
    mac_max = max(vals(:));
end

function local_cleanup_paths(paths)
    for i = 1:numel(paths)
        if isfolder(paths{i})
            rmpath(paths{i});
        end
    end
end
