% ==========================================================================
% Pipeline 1 — Step 09
%
% File:
%   script_beam_model_08_interpolate_and_synthesize_wave_force_raos.m
%
% Purpose:
%   Interpolate the one-heading modal wave excitation-force RAO from Script 06
%   onto Script 01's absolute wave-frequency grid, then synthesize directional
%   modal excitation RAOs over Script 01's directional beta grid.
%
% This script does NOT:
%   - calculate hydrodynamic radiation coefficients,
%   - calculate hydrostatic stiffness,
%   - build a response/FRF operator,
%   - apply a sea spectrum or generate wave amplitudes.
%
% Physical role in the pipeline:
%   Script 06 gives the vessel wave-loading RAO for one reference heading.
%   Script 09 turns that into a directional loading kernel G_beta_abs that can
%   later be combined with sea-state spectra and speed-dependent forward
%   operators.
%
% Run order:
%   01) script_beam_model_01_define_parameters.m
%   06) script_beam_model_06_wave_force_rao.py
%   09) this script
%
% Inputs:
%   data/01_beam_model/data_beam_model_01_time_frequency_axis.mat
%       tf.omega_wave_grid or tf.omega_abs fallback
%
%   data/01_beam_model/data_beam_model_01_sea_state_and_encounter.mat
%       encounter.directional_beta_deg
%       encounter.beta_deg
%
%   data/01_beam_model/data_beam_model_06_wave_force_rao.mat
%       wave_force_rao.omega
%       wave_force_rao.excitation_force_rao
%       wave_force_rao.mode_names
%       wave_force_rao.mode_indices
%       wave_force_rao.wave_direction_rad
%
% Output:
%   data/01_beam_model/data_beam_model_08_wave_force_rao_directional.mat
%
% Saved MATLAB variable:
%   wave_force_rao_directional
%
% Main fields:
%   wave_force_rao_directional.omega_abs        (Nw x 1)
%   wave_force_rao_directional.f_abs            (Nw x 1)
%   wave_force_rao_directional.omega_source     (Ncap x 1)
%   wave_force_rao_directional.beta_deg         (Nbeta x 1)
%   wave_force_rao_directional.beta_rad         (Nbeta x 1)
%   wave_force_rao_directional.reference_beta_deg
%   wave_force_rao_directional.G_ref_abs        (Nw x Nm)
%   wave_force_rao_directional.G_beta_abs       (Nw x Nbeta x Nm)
%   wave_force_rao_directional.mode_names       (Nm x 1 string)
%   wave_force_rao_directional.mode_indices     (Nm x 1)
%
% Matrix order:
%   G_beta_abs(k,j,m) means:
%       k = absolute wave-frequency index,
%       j = wave-direction index,
%       m = modal DOF index.
% ==========================================================================

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 09: interpolate and synthesize directional wave-force RAOs\n');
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
        break;
    end

    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end

    repo_root = parent;
end

data_beam = fullfile(repo_root, 'data', '01_beam_model');

%% Files

tf_mat  = fullfile(data_beam, 'data_beam_model_01_time_frequency_axis.mat');
sea_mat = fullfile(data_beam, 'data_beam_model_01_sea_state_and_encounter.mat');
rao_mat = fullfile(data_beam, 'data_beam_model_06_wave_force_rao.mat');
out_mat = fullfile(data_beam, 'data_beam_model_08_wave_force_rao_directional.mat');

local_assert_file(tf_mat);
local_assert_file(sea_mat);
local_assert_file(rao_mat);

%% Options

% REVISION: source of the DIRECTIONAL dependence.
%   "capytaine_directional" - Capytaine diffraction per heading from Script
%                             06b, mirrored with G(beta) = G(360-beta).
%                             Use this for the paper.
%   "synthetic_symmetric"   - previous synthetic shaping WITHOUT the odd
%                             sin phase terms (mirror-symmetric). Only as a
%                             stop-gap while Script 06b runs; it limits each
%                             A_k to rank <= 5 in beta.
%   "synthetic_legacy"      - previous synthetic shaping with the sin phase
%                             terms. Breaks the port-starboard symmetry of the
%                             hull; do NOT use for reported results.
rao_source = "capytaine_directional";
rao_dir_mat = fullfile(data_beam, 'data_beam_model_06b_wave_force_rao_directional.mat');

interp_method = 'makima';

% REVISION 4: interpolation of the Capytaine RAOs in HEADING, from the
% solved headings (e.g. 5 deg) to the Script 01 grid (90:1:270), in the same
% way as they are interpolated in frequency. The excitation is symmetric
% about 180 deg, so the source is mirrored before interpolating.
%   "spline", "makima", "pchip", "linear" - interpolate (choose from the
%                                           validation table below)
%   "none"  - keep only the headings solved by Script 06b (5-deg grid)
% Validation 13 Nov (5 headings x 12 frequencies not in the main run), error
% relative to each mode's largest force: makima median 0.2 %, 95th pct 3.3 %,
% max 8.6 %. Spline overshoots more (max 12.6 %). The largest errors are all
% at 92.5 deg and omega > 2.4 rad/s: near beam seas the excitation has narrow
% lobes (~1-3 deg wide) that the 5-deg Capytaine grid does not resolve.
beta_interp_method = "makima";

% Validation of the interpolation: a separate Script 06b run at headings
% and frequencies that are NOT in the main run, e.g.
%   python script_beam_model_06b_wave_force_rao_directional.py ^
%     --betas 92.5,112.5,137.5,157.5,177.5 --omega-stride 20 --omega-offset 2 ^
%     --check-mirror "" --output data_beam_model_06b_validation.mat
% If that file exists, this script compares every interpolation method with
% it and writes a table and a figure. If it does not exist, it is skipped.
validation_mat = fullfile(data_beam, 'data_beam_model_06b_validation.mat');
hold_last_above_source_band = true;
zero_below_source_band = true;

% Optional diagnostics. Keep disabled by default because Script 09's primary
% output is pipeline data, not figures.
do_plot = false;
save_plots = false;
fig_dir = fullfile(repo_root, 'diagnostics', '01_beam_model', '09_wave_force_rao_directional');
if save_plots && ~isfolder(fig_dir)
    mkdir(fig_dir);
end

%% Load target absolute wave-frequency grid

S = load(tf_mat, 'tf');
if ~isfield(S, 'tf')
    error('Missing variable tf in %s.', tf_mat);
end

tf = S.tf;
if isfield(tf, 'omega_wave_grid')
    omega_abs = double(tf.omega_wave_grid(:));
elseif isfield(tf, 'omega_abs')
    omega_abs = double(tf.omega_abs(:));
else
    error('Could not find tf.omega_wave_grid or tf.omega_abs in %s.', tf_mat);
end

f_abs = omega_abs ./ (2*pi);

if isempty(omega_abs)
    error('Target absolute wave-frequency grid is empty.');
end
if any(~isfinite(omega_abs)) || any(omega_abs <= 0)
    error('Target absolute wave-frequency grid must contain positive finite values.');
end
if ~issorted(omega_abs)
    error('Target absolute wave-frequency grid must be sorted ascending.');
end

%% Load directional beta grid and reference heading

S = load(sea_mat, 'encounter');
if ~isfield(S, 'encounter')
    error('Missing variable encounter in %s.', sea_mat);
end

encounter = S.encounter;

if isfield(encounter, 'directional_beta_deg')
    beta_deg = double(encounter.directional_beta_deg(:));
elseif isfield(encounter, 'synthetic_beta_deg')
    beta_deg = double(encounter.synthetic_beta_deg(:));
elseif isfield(encounter, 'beta_deg')
    beta_deg = double(encounter.beta_deg(:));
else
    error('Could not find encounter.directional_beta_deg or encounter.beta_deg in %s.', sea_mat);
end

beta_rad = deg2rad(beta_deg);

if isfield(encounter, 'beta_deg')
    reference_beta_deg = double(encounter.beta_deg);
    reference_beta_deg = reference_beta_deg(1);
elseif isfield(encounter, 'support_beta_deg')
    reference_beta_deg = double(encounter.support_beta_deg);
    reference_beta_deg = reference_beta_deg(1);
else
    reference_beta_deg = 180.0;
end
reference_beta_rad = deg2rad(reference_beta_deg);

%% Load one-heading wave-force RAO from Script 06

S = load(rao_mat, 'wave_force_rao');
if ~isfield(S, 'wave_force_rao')
    error('Missing variable wave_force_rao in %s.', rao_mat);
end

wave_force_rao = S.wave_force_rao;

required_fields = {'omega', 'excitation_force_rao'};
for i = 1:numel(required_fields)
    if ~isfield(wave_force_rao, required_fields{i})
        error('wave_force_rao is missing required field: %s', required_fields{i});
    end
end

omega_source = double(wave_force_rao.omega(:));
G_ref_source = wave_force_rao.excitation_force_rao;
G_ref_source = local_force_to_NwNm(G_ref_source, numel(omega_source), 'wave_force_rao.excitation_force_rao');
G_ref_source = complex(G_ref_source);

if isempty(omega_source)
    error('wave_force_rao.omega is empty.');
end
if any(~isfinite(omega_source)) || any(omega_source <= 0)
    error('wave_force_rao.omega must contain positive finite values.');
end
if ~issorted(omega_source)
    error('wave_force_rao.omega must be sorted ascending.');
end

Nm = size(G_ref_source, 2);
mode_names = local_get_mode_names(wave_force_rao, Nm);
mode_indices = local_get_mode_indices(wave_force_rao, Nm);

if isfield(wave_force_rao, 'wave_direction_rad')
    source_wave_direction_rad = double(wave_force_rao.wave_direction_rad);
    source_wave_direction_rad = source_wave_direction_rad(1);
else
    source_wave_direction_rad = reference_beta_rad;
end
source_wave_direction_deg = rad2deg(source_wave_direction_rad);

%% Interpolate reference-heading RAO onto target absolute wave-frequency grid

G_ref_abs = local_interp_complex( ...
    G_ref_source, ...
    omega_source, ...
    omega_abs, ...
    interp_method, ...
    hold_last_above_source_band, ...
    zero_below_source_band);

%% Build directional RAOs (REVISION)

switch char(rao_source)
    case 'capytaine_directional'
        local_assert_file(rao_dir_mat);
        S = load(rao_dir_mat, 'wave_force_rao_directional_cpt');
        cpt_dir = S.wave_force_rao_directional_cpt;

        % Keep only target headings that Script 06b solved (directly or via
        % the mirror 360-beta). With --beta-step 5 this turns the 1-deg grid
        % from Script 01 into 90:5:270. Downstream scripts read beta_deg from
        % this script's output, so they follow automatically.
        beta_solved = double(cpt_dir.beta_deg(:));
        beta_eff = beta_deg;
        beta_eff(beta_eff > 180 + 1e-9) = 360 - beta_eff(beta_eff > 180 + 1e-9);
        keep = arrayfun(@(b) any(abs(beta_solved - b) < 1e-6), beta_eff);
        if beta_interp_method ~= "none"
            keep(:) = true;        % interpolate every target heading instead
            fprintf('Heading interpolation (%s): %d solved headings -> %d target headings.\n', ...
                beta_interp_method, numel(beta_solved), numel(beta_deg));
        end
        if ~all(keep)
            fprintf(['Directional grid reduced to the headings solved by Script 06b: ' ...
                     '%d of %d (%.4g..%.4g deg).\n'], nnz(keep), numel(keep), ...
                min(beta_deg(keep)), max(beta_deg(keep)));
            beta_deg = beta_deg(keep);
            beta_rad = deg2rad(beta_deg);
        end
        G_beta_abs = local_directional_from_capytaine( ...
            cpt_dir, beta_deg, omega_abs, interp_method, ...
            hold_last_above_source_band, zero_below_source_band, beta_interp_method);

        if isfile(validation_mat)
            local_validate_interpolation(cpt_dir, validation_mat, interp_method, ...
                hold_last_above_source_band, zero_below_source_band, ...
                fullfile(repo_root, 'diagnostics', '01_beam_model', '08_interpolation_check'));
        else
            fprintf('No validation file (%s); interpolation check skipped.\n', validation_mat);
        end
        directional_note = "Directional dependence from Capytaine diffraction per heading (Script 06b), mirrored G(beta) = G(360-beta).";

        % Consistency: the head-sea column should match Script 06.
        [~, j180] = min(abs(beta_deg - 180));
        if abs(beta_deg(j180) - 180) < 1e-9
            d = norm(squeeze(G_beta_abs(:, j180, :)) - G_ref_abs, 'fro') / ...
                max(norm(G_ref_abs, 'fro'), realmin);
            fprintf('Head-sea check, Script 06b vs Script 06: relative difference %.2e\n', d);
        end

    case 'synthetic_symmetric'
        G_beta_abs = local_build_synthetic_directional_raos( ...
            G_ref_abs, beta_deg, reference_beta_deg, false);
        directional_note = "Directional dependence is SYNTHETIC (symmetric amplitude shaping only).";

    case 'synthetic_legacy'
        warning(['synthetic_legacy breaks the port-starboard symmetry of the ' ...
                 'hull and must not be used for reported results.']);
        G_beta_abs = local_build_synthetic_directional_raos( ...
            G_ref_abs, beta_deg, reference_beta_deg, true);
        directional_note = "Directional dependence is SYNTHETIC (legacy, with odd phase terms).";

    otherwise
        error('Unknown rao_source: %s', rao_source);
end

Nw = numel(omega_abs);
Nbeta = numel(beta_deg);

%% Pack output struct

wave_force_rao_directional = struct();
wave_force_rao_directional.description = ...
    "Directional modal wave-force RAOs (source: " + string(rao_source) + ").";
wave_force_rao_directional.rao_source = string(rao_source);
wave_force_rao_directional.omega_abs = omega_abs;
wave_force_rao_directional.f_abs = f_abs;
wave_force_rao_directional.omega_source = omega_source;
wave_force_rao_directional.f_source = omega_source ./ (2*pi);
wave_force_rao_directional.beta_deg = beta_deg;
wave_force_rao_directional.beta_rad = beta_rad;
wave_force_rao_directional.reference_beta_deg = reference_beta_deg;
wave_force_rao_directional.reference_beta_rad = reference_beta_rad;
wave_force_rao_directional.source_wave_direction_deg = source_wave_direction_deg;
wave_force_rao_directional.source_wave_direction_rad = source_wave_direction_rad;
wave_force_rao_directional.G_ref_source = G_ref_source;
wave_force_rao_directional.G_ref_abs = G_ref_abs;
wave_force_rao_directional.G_beta_abs = G_beta_abs;
wave_force_rao_directional.mode_names = mode_names;
wave_force_rao_directional.mode_indices = mode_indices;
wave_force_rao_directional.Nw = Nw;
wave_force_rao_directional.Nbeta = Nbeta;
wave_force_rao_directional.Nm = Nm;
wave_force_rao_directional.matrix_order = "G_beta_abs: omega_abs, beta, mode";
wave_force_rao_directional.rao_definition = "complex modal force per unit wave amplitude";
wave_force_rao_directional.interp_method = interp_method;
wave_force_rao_directional.beta_interp_method = string(beta_interp_method);
wave_force_rao_directional.hold_last_above_source_band = hold_last_above_source_band;
wave_force_rao_directional.zero_below_source_band = zero_below_source_band;
wave_force_rao_directional.source_wave_force_rao_mat = rao_mat;
wave_force_rao_directional.source_tf_mat = tf_mat;
wave_force_rao_directional.source_sea_enc_mat = sea_mat;
wave_force_rao_directional.source_script = "script_beam_model_09_interpolate_and_synthesize_wave_force_raos.m";
wave_force_rao_directional.notes = [ ...
    directional_note, " ", ...
    "Script 09 is independent of sea state and forward speed. ", ...
    "Sea spectra are applied later; speed enters through encounter-frequency forward operators." ...
];

%% Save

if isfile(out_mat)
    delete(out_mat);
end
save(out_mat, 'wave_force_rao_directional', '-v7.3');

fprintf('Wrote:\n  %s\n', out_mat);
fprintf('  Source RAO grid: [%.6f, %.6f] rad/s, N=%d\n', ...
    min(omega_source), max(omega_source), numel(omega_source));
fprintf('  Target omega_abs: [%.6f, %.6f] rad/s, N=%d\n', ...
    min(omega_abs), max(omega_abs), Nw);
fprintf('  Beta grid:        [%.3f, %.3f] deg, N=%d\n', ...
    min(beta_deg), max(beta_deg), Nbeta);
fprintf('  Modes:            %d\n', Nm);
fprintf('  Matrix order:     omega_abs, beta, mode\n');

%% Optional diagnostic plot

if do_plot
    m = 1;
    fig = figure('Color', 'w', 'Name', '09_wave_force_rao_interpolation_mode_01');
    tiledlayout(2,1, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile;
    plot(omega_source, real(G_ref_source(:,m)), 'o-', 'LineWidth', 1.1); hold on;
    plot(omega_abs, real(G_ref_abs(:,m)), '-', 'LineWidth', 1.3);
    grid on; box on;
    xlabel('\omega [rad/s]');
    ylabel('Real(G)');
    legend('Script 06 grid', 'Target grid', 'Location', 'best');
    title(sprintf('Reference-heading RAO interpolation, %s', mode_names(m)), 'Interpreter', 'none');

    nexttile;
    plot(omega_source, imag(G_ref_source(:,m)), 'o-', 'LineWidth', 1.1); hold on;
    plot(omega_abs, imag(G_ref_abs(:,m)), '-', 'LineWidth', 1.3);
    grid on; box on;
    xlabel('\omega [rad/s]');
    ylabel('Imag(G)');
    legend('Script 06 grid', 'Target grid', 'Location', 'best');

    if save_plots
        exportgraphics(fig, fullfile(fig_dir, '09_wave_force_rao_interpolation_mode01.png'), 'Resolution', 200);
        savefig(fig, fullfile(fig_dir, '09_wave_force_rao_interpolation_mode01.fig'));
    end
end

fprintf('Done.\n');

%% Local helpers

function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function names = local_get_mode_names(wave_force_rao, Nm)
    if isfield(wave_force_rao, 'mode_names')
        raw = wave_force_rao.mode_names;
        try
            names = string(raw(:));
        catch
            names = strings(0,1);
        end
    else
        names = strings(0,1);
    end

    if numel(names) ~= Nm
        names = strings(Nm,1);
        for i = 1:Nm
            names(i) = sprintf('mode%02d', i);
        end
    end
end

function idx = local_get_mode_indices(wave_force_rao, Nm)
    if isfield(wave_force_rao, 'mode_indices')
        idx = double(wave_force_rao.mode_indices(:));
    else
        idx = (1:Nm).';
    end

    if numel(idx) ~= Nm
        idx = (1:Nm).';
    end
end

function F = local_force_to_NwNm(raw, Nw, label)
    A = squeeze(raw);
    if ndims(A) ~= 2
        error('%s: expected 2D after squeeze, got size=%s', label, mat2str(size(A)));
    end

    if size(A,1) == Nw
        F = A;
    elseif size(A,2) == Nw
        F = A.';
    else
        error('%s: cannot map to (Nw x Nm). size=%s, Nw=%d', label, mat2str(size(A)), Nw);
    end
end

function Y = local_interp_complex(F_NwNm, omega_src, omega_tgt, method, hold_last, zero_below)
    Ntarget = numel(omega_tgt);
    Nm = size(F_NwNm, 2);
    Y = complex(zeros(Ntarget, Nm), 0.0);

    idx_in = omega_tgt >= omega_src(1) & omega_tgt <= omega_src(end);
    idx_lo = omega_tgt < omega_src(1);
    idx_hi = omega_tgt > omega_src(end);

    for m = 1:Nm
        y_src = F_NwNm(:,m);
        y = complex(zeros(Ntarget,1), 0.0);

        y(idx_in) = interp1(omega_src, y_src, omega_tgt(idx_in), method);

        if any(idx_lo)
            if zero_below
                y(idx_lo) = complex(0.0, 0.0);
            else
                y(idx_lo) = y_src(1);
            end
        end

        if any(idx_hi)
            if hold_last
                y(idx_hi) = y_src(end);
            else
                y(idx_hi) = complex(0.0, 0.0);
            end
        end

        Y(:,m) = y;
    end
end

function G_beta = local_directional_from_capytaine(cpt_dir, beta_deg, omega_abs, ...
    interp_method, hold_last_above_source_band, zero_below_source_band, beta_interp_method)
    % REVISION 4: directional RAOs from Script 06b on the target (omega, beta)
    % grid. Step 1: interpolate every solved heading in frequency. Step 2:
    % mirror about 180 deg (G(beta) = G(360-beta)) and interpolate in heading
    % with beta_interp_method ("none": every target heading must be solved).
    omega_src = double(cpt_dir.omega(:));
    beta_src = double(cpt_dir.beta_deg(:));
    Gsrc = complex(cpt_dir.excitation_force_rao);   % [Nw_src x Nb_src x Nm]
    Nm = size(Gsrc, 3);
    Nbs = numel(beta_src);
    Nw = numel(omega_abs);

    Gw = complex(zeros(Nw, Nbs, Nm), 0);             % solved headings, target omega
    for js = 1:Nbs
        G_src_j = reshape(Gsrc(:, js, :), numel(omega_src), Nm);
        Gw(:, js, :) = reshape(local_interp_complex(G_src_j, omega_src, omega_abs, ...
            interp_method, hold_last_above_source_band, zero_below_source_band), Nw, 1, Nm);
    end

    G_beta = local_interp_heading(Gw, beta_src, beta_deg, beta_interp_method);
end

function Gt = local_interp_heading(Gw, beta_src, beta_tgt, method)
    % Gw: [Nw x Nbs x Nm] on beta_src (within (0, 180]); returns [Nw x Nbt x Nm].
    beta_src = beta_src(:);
    beta_tgt = beta_tgt(:);
    [Nw, Nbs, Nm] = size(Gw);
    Nbt = numel(beta_tgt);
    if string(method) == "none"
        Gt = complex(zeros(Nw, Nbt, Nm), 0);
        for j = 1:Nbt
            b = beta_tgt(j); if b > 180 + 1e-9, b = 360 - b; end
            [dist, js] = min(abs(beta_src - b));
            if dist > 1e-6
                error(['Heading %.6g deg was not solved in Script 06b. Set ' ...
                       'beta_interp_method, or run 06b on a grid with every target heading.'], b);
            end
            Gt(:, j, :) = Gw(:, js, :);
        end
        return;
    end
    % Mirror about 180 deg so the interpolant is symmetric and smooth there.
    if abs(beta_src(end) - 180) > 1e-9
        error('Heading interpolation needs 180 deg among the solved headings.');
    end
    beta_ext = [beta_src; 360 - flipud(beta_src(1:end-1))];
    G_ext = cat(2, Gw, flip(Gw(:, 1:end-1, :), 2));
    if any(beta_tgt < beta_ext(1) - 1e-9 | beta_tgt > beta_ext(end) + 1e-9)
        error('Target headings must lie within [%.4g, %.4g] deg.', beta_ext(1), beta_ext(end));
    end
    Y = reshape(permute(G_ext, [2 1 3]), numel(beta_ext), Nw*Nm);   % heading along rows
    Yt = interp1(beta_ext, real(Y), beta_tgt, char(method)) + ...
        1i * interp1(beta_ext, imag(Y), beta_tgt, char(method));
    Gt = permute(reshape(Yt, Nbt, Nw, Nm), [2 1 3]);
end

function local_validate_interpolation(cpt_dir, validation_mat, interp_method, ...
    hold_last, zero_below, out_dir)
    % Compare interpolated RAOs with Capytaine at headings and frequencies
    % that were not in the main Script 06b run. Error per (omega, beta, mode):
    %   |G_interp - G_capytaine| / max over solved headings |G(omega, :, mode)|
    % (normalised per mode and frequency, like the mirror check in 06b).
    V = load(validation_mat, 'wave_force_rao_directional_cpt');
    V = V.wave_force_rao_directional_cpt;
    omega_v = double(V.omega(:));
    beta_v = double(V.beta_deg(:));
    Gv = complex(V.excitation_force_rao);           % [Nwv x Nbv x Nm]
    omega_src = double(cpt_dir.omega(:));
    beta_src = double(cpt_dir.beta_deg(:));
    Gsrc = complex(cpt_dir.excitation_force_rao);
    Nm = size(Gsrc, 3);
    Nwv = numel(omega_v);
    Nbs = numel(beta_src);

    Gw = complex(zeros(Nwv, Nbs, Nm), 0);
    for js = 1:Nbs
        Gw(:, js, :) = reshape(local_interp_complex(reshape(Gsrc(:, js, :), [], Nm), ...
            omega_src, omega_v, interp_method, hold_last, zero_below), Nwv, 1, Nm);
    end
    scale = reshape(max(abs(Gw), [], 2), Nwv, 1, Nm);   % per omega and mode
    % Second normalisation: the mode's largest force over ALL validation
    % frequencies and headings. A mode that is barely excited at some
    % frequency gives a huge "local" relative error that carries no energy.
    scale_g = reshape(max(max(abs(Gw), [], 1), [], 2), 1, 1, Nm);

    methods = ["linear", "pchip", "makima", "spline"];
    rows = {};
    err_w = zeros(Nwv, numel(methods));
    for im = 1:numel(methods)
        Gi = local_interp_heading(Gw, beta_src, beta_v, methods(im));
        e = abs(Gi - Gv) ./ max(scale, realmin);           % [Nwv x Nbv x Nm]
        err_w(:, im) = max(max(e, [], 3), [], 2);
        lo = omega_v <= 2.5;                                % where the sea states carry energy
        ev = e(:); el = e(lo, :, :); el = el(:);
        eg = abs(Gi - Gv) ./ max(scale_g, realmin);       % global normalisation
        egv = eg(:); egl = eg(lo, :, :); egl = egl(:);
        rows(end+1, :) = {methods(im), median(ev), prctile(ev, 95), max(ev), ...
            median(el), max(el), median(egv), prctile(egv, 95), max(egv), max(egl)}; %#ok<AGROW>
        if methods(im) == "spline"
            % Worst points, for diagnosis.
            [~, ord] = sort(e(:), 'descend');
            [iw, ib, imd] = ind2sub(size(e), ord(1:min(12, numel(ord))));
            W = table(omega_v(iw), beta_v(ib), imd, abs(Gv(sub2ind(size(Gv), iw, ib, imd))), ...
                abs(Gi(sub2ind(size(Gi), iw, ib, imd))), scale(sub2ind(size(scale), iw, ones(size(iw)), imd)), ...
                reshape(scale_g(imd), [], 1), e(ord(1:numel(iw))), ...
                'VariableNames', {'omega', 'beta', 'mode', 'absG_capytaine', 'absG_interp', ...
                'scale_local', 'scale_global', 'err_local'});
        end
    end
    T = cell2table(rows, 'VariableNames', {'Method', 'Median', 'P95', 'Max', ...
        'Median_w_le_2p5', 'Max_w_le_2p5', 'MedianGlobal', 'P95Global', 'MaxGlobal', ...
        'MaxGlobal_w_le_2p5'});
    fprintf('\nInterpolation check against %d Capytaine headings x %d frequencies:\n', ...
        numel(beta_v), Nwv);
    fprintf(['(local: relative to the largest force over headings at that frequency;\n' ...
             ' global: relative to the mode''s largest force over all frequencies and headings)\n']);
    disp(T);
    fprintf('Worst 12 points (spline, local error):\n');
    disp(W);

    if ~isfolder(out_dir), mkdir(out_dir); end
    writetable(T, fullfile(out_dir, 'interpolation_check_summary.csv'));
    Tw = array2table([omega_v err_w], 'VariableNames', ['omega', cellstr(methods)]);
    writetable(Tw, fullfile(out_dir, 'interpolation_check_per_frequency.csv'));

    fig = figure('Color', 'w', 'Position', [100 100 760 420]);
    semilogy(omega_v, err_w, 'o-', 'LineWidth', 1.2); grid on; box on;
    xlabel('\omega [rad/s]'); ylabel('max relative error over headings and modes');
    legend(cellstr(methods), 'Location', 'northwest');
    title('Heading + frequency interpolation of the excitation RAOs vs Capytaine');
    exportgraphics(fig, fullfile(out_dir, 'interpolation_check.png'), 'Resolution', 150);
    fprintf('Written: %s\n', out_dir);

    % Also show the RAO against heading at the validation frequencies for
    % the first few modes (solved headings, interpolant, validation points).
    fig = figure('Color', 'w', 'Position', [100 100 1200 700]);
    tl = tiledlayout(min(Nm, 4), min(Nwv, 4), 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, 'Excitation |G| vs heading: o solved, line spline, x validation');
    iw_sel = unique(round(linspace(1, Nwv, min(Nwv, 4))));
    bf = (beta_src(1):0.25:180).';
    Gf = local_interp_heading(Gw, beta_src, bf, "spline");
    for m = 1:min(Nm, 4)
        for iw = iw_sel
            ax = nexttile; hold(ax, 'on');
            plot(ax, beta_src, abs(Gw(iw, :, m)), 'ko', 'MarkerSize', 4);
            plot(ax, bf, abs(Gf(iw, :, m)), 'b-');
            plot(ax, beta_v, abs(Gv(iw, :, m)), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
            grid(ax, 'on'); box(ax, 'on');
            title(ax, sprintf('mode %d, \\omega = %.2f', m, omega_v(iw)));
        end
    end
    exportgraphics(fig, fullfile(out_dir, 'rao_vs_heading.png'), 'Resolution', 150);
end

function G_beta = local_build_synthetic_directional_raos(G_ref, beta_deg, reference_beta_deg, include_odd_phase)
    if nargin < 4
        include_odd_phase = true;
    end
    % G_ref:  [Nw x Nm]
    % G_beta: [Nw x Nbeta x Nm]
    [Nw, Nm] = size(G_ref);
    Nbeta = numel(beta_deg);

    % Existing synthetic coefficients retained for continuity with the earlier
    % pipeline. They define mode-dependent amplitude and phase variation about
    % the reference heading.
    c0 = [0.55, 0.80, 0.65, 0.60, 0.55, 0.50, 0.45, 0.40];
    c1 = [0.35, 0.10, 0.20, 0.22, 0.25, 0.28, 0.30, 0.32];
    c2 = [0.10, 0.10, 0.15, 0.18, 0.20, 0.22, 0.25, 0.28];

    gamma1 = [0.20, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20];
    gamma2 = [0.05, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10];

    if Nm > numel(c0)
        error(['Synthetic directional shaping arrays are currently defined only up to %d modes. ' ...
               'Either reduce the number of modes or extend c0/c1/c2/gamma1/gamma2.'], numel(c0));
    end

    G_beta = complex(zeros(Nw, Nbeta, Nm), 0.0);

    for j = 1:Nbeta
        theta = deg2rad(beta_deg(j) - reference_beta_deg);

        for m = 1:Nm
            amp = c0(m) + c1(m)*cos(theta) + c2(m)*cos(2*theta);
            amp = max(amp, 0.05);

            if include_odd_phase
                % Odd in theta: makes G(beta) differ from G(360-beta),
                % which a symmetric hull cannot produce.
                phs = exp(1i * (gamma1(m)*sin(theta) + gamma2(m)*sin(2*theta)));
            else
                phs = 1;
            end

            G_beta(:,j,m) = amp .* phs .* G_ref(:,m);
        end
    end
end
