% ==========================================================================
% Forward Problem (FP) — Step 03
%
% File:
%   script_forward_problem_03_compute_response_covariances.m
%
% Purpose:
%   Generate response cross-spectral matrices for every requested:
%       - forward speed U,
%       - sea state,
%       - directional truth case type,
%       - sensor configuration,
%       - SNR level.
%
% Inputs:
%   data/02_solve_forward_problem/data_forward_problem_01_settings_<tag>.mat
%   data/02_solve_forward_problem/data_forward_problem_02_sensor_configs_<tag>.mat
%   data/01_beam_model/data_beam_model_09_wave_forces_directional.mat
%   data/01_beam_model/data_beam_model_10_forward_operator_U###_directional.mat
%
% Required Pipeline 1 forward fields:
%   forward.H_modal_abs_beta      [Nw x Nbeta x Nm x Nm]
%   forward.G_beta_abs            [Nw x Nbeta x Nm]
%   forward.omega_enc_abs_beta    [Nw x Nbeta]
%   forward.valid_enc_abs_beta    [Nw x Nbeta]
%   forward.Phi_disp              [Ndisp x Nm]
%   forward.Phi_strain            [Ne x Nm]
%
% Backward-compatible aliases are accepted:
%   H_modal_enc, omega_enc, valid_enc.
%
% Output:
%   data/02_solve_forward_problem/
%       data_forward_problem_03_response_covariances_<tag>_U###_<sea>_<case>_<snr>.mat
%
% Diagnostics:
%   diagnostics/02_solve_forward_problem/03_response_covariances_<tag>/
%
% Notes:
%   This script generates response PSD/covariance data only. It does not solve
%   the inverse problem. It stores the selected-sensor unit wave-amplitude
%   operator T_sensor_unit so the inverse pipeline can form the power operator
%   consistently.
% ==========================================================================

clearvars; close all; clc;

tag = "default";

% REVISION 7: run controls.
%   fp03_run_mode = "all"                everything (snapshot + Welch data and
%                                         the extra realisations below)
%                 = "realizations_only"  only the extra Welch realisations;
%                                         the existing data files and the FP03
%                                         summary are left untouched
% Records (REVISION 12): the same sea state measured again, with a new
% random wave record and new noise (seed = rng seed + 1000*r + U, so record
% r is the same wave record at every SNR and every segment count). Files
% get the suffix _r01.._rNN. Every reported error is a median [min, max]
% over these records (Script 02 defines a case per record).
%   sets           which (sea, case type, U, SNR) get records, and which
%                  Welch segment counts are saved (5/20/100 come from the
%                  same record: the first 5, 20, 100 segments)
%   skip_existing  do not regenerate a record whose files all exist
fp03_run_mode = "realizations_only";
rz_cfg = struct();
rz_cfg.enabled = true;
rz_cfg.n = 10;                          % records per data set
rz_cfg.skip_existing = true;
rz_cfg.sensor_config_index = 1;
rz_cfg.sets = struct( ...
    'sea_names',  {["Tp5s" "Tp9s" "Tp15s"], ["Tp5s" "Tp15s"], "Tp9s",            "Tp9s"}, ...
    'case_types', {"unidirectional",        "multidirectional", "multidirectional", "multidirectional"}, ...
    'U_list',     {[0 5 10],                0,                  0,                  [5 10]}, ...
    'snr_list',   {20,                      20,                 [5 10 20 30],       20}, ...
    'n_segments_list', {100,                100,                [5 20 100],         100});
% REVISION 17: two-peaked sea = wind sea + swell, independent and added.
% Each part is a library sea scaled to a fraction of its energy, with its
% own mean heading and spreading. The parts are chosen to be separate in
% frequency (T_p 9 vs 15 s) and in heading (head sea vs 60 deg off the bow,
% inside the identifiable range 90-180 deg).
bimodal = struct();
bimodal.name = "Bimodal";
bimodal.parts = struct( ...
    'sea',           {"Tp9s", "Tp15s"}, ...     % library sea states
    'fraction',      {0.5,    0.5},     ...     % share of each part's energy
    'beta_mean_deg', {180,    120},     ...     % mean heading [deg]
    'spreading_s',   {2,      10});              % cos^2s spreading (10: narrow swell)
rz_cfg.sets(end+1) = struct('sea_names', bimodal.name, 'case_types', "multidirectional", ...
    'U_list', 0, 'snr_list', 20, 'n_segments_list', 100);
% set 5: two-peaked sea at U = 0                     (section BM)
% set 1: unidirectional, all sea states and speeds   (section SS)
% set 2: spread Tp 5 and 15 s at U = 0               (section SS)
% set 3: spread Tp 9 s at U = 0, the reference: all SNR and segment counts
%        (sections EQ, HP, SS, RB)
% set 4: spread Tp 9 s at speed                      (section SS)

fprintf('============================================================\n');
fprintf('FP03: compute response covariance truth data\n');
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

addpath(fullfile(repo_root, 'src', '01_beam_model', 'utils'));   % fcn_encounter_frf

%% Files
settings_file = fullfile(repo_root, 'data', '02_solve_forward_problem', ...
    "data_forward_problem_01_settings_" + tag + ".mat");
sensor_file = fullfile(repo_root, 'data', '02_solve_forward_problem', ...
    sprintf('data_forward_problem_02_sensor_configs_%s.mat', tag));

if ~isfile(settings_file), error('Missing FP01 settings: %s', settings_file); end
if ~isfile(sensor_file), error('Missing FP02 sensor configs: %s', sensor_file); end

load(settings_file, 'settings', 'paths');
Scfg = load(sensor_file, 'sensor_configs');
sensor_configs = Scfg.sensor_configs;

if ~isfield(paths, 'wave_forces_directional_file') || ~isfile(paths.wave_forces_directional_file)
    error('Missing wave-forces file from Pipeline 1 Script 10: %s', paths.wave_forces_directional_file);
end

W = load(paths.wave_forces_directional_file, 'wave_forces_directional');
if ~isfield(W, 'wave_forces_directional') || ~isstruct(W.wave_forces_directional)
    error('Expected struct wave_forces_directional in %s.', paths.wave_forces_directional_file);
end
wave_forces = W.wave_forces_directional;

%% Settings
U_list = double(settings.truth.U_list(:).');
case_types = string(settings.truth.case_types(:)).';
snr_db_list = double(settings.noise.snr_db_list(:).');

if isfield(settings.direction, 'beta_mean_deg')
    beta_mean_deg = double(settings.direction.beta_mean_deg);
else
    beta_mean_deg = 180.0;
end
if isfield(settings.direction, 'spreading_s')
    spreading_s = double(settings.direction.spreading_s);
else
    spreading_s = 2.0;
end

if isfield(settings.noise, 'active_model')
    noise_model = string(settings.noise.active_model);
elseif isfield(settings.noise, 'model')
    noise_model = string(settings.noise.model);
else
    noise_model = "constant_white_diagonal_psd_from_global_snr";
end

supported_noise_models = [ ...
    "finite_realization_frequency_domain", ...
    "deterministic_expected_covariance" ...
];
if ~any(noise_model == supported_noise_models)
    error('Unsupported settings.noise.active_model: %s', noise_model);
end
rng(settings.rng.seed, settings.rng.method);
n_cov_realizations = double(settings.noise.realization.n_covariance_realizations);   % default N_r
if isfield(settings.noise.realization, 'n_covariance_realizations_list')
    Nr_list = unique(double(settings.noise.realization.n_covariance_realizations_list(:).'));
else
    Nr_list = n_cov_realizations;
end
if ~ismember(n_cov_realizations, Nr_list)
    Nr_list = unique([Nr_list n_cov_realizations]);
end
i_default_Nr = find(Nr_list == n_cov_realizations, 1);
if isfield(settings.noise.realization, 'amplitude_model')
    amplitude_model = string(settings.noise.realization.amplitude_model);
else
    amplitude_model = "random_phase";
end
fprintf('Wave amplitude model per snapshot: %s\n', amplitude_model);
fprintf('Averaging: N_r = %s (default %d). Snapshots are nested.\n', ...
    mat2str(Nr_list), n_cov_realizations);
time_series_settings = settings.time_series;

% REVISION 5: optional Welch measurement (time series -> Welch cross-spectra).
welch_cfg = struct('enabled', false);
welch_checks = table();      % one row per Welch data set (all configs and SNRs)
if isfield(settings, 'measurement') && isfield(settings.measurement, 'welch')
    welch_cfg = settings.measurement.welch;
end
if welch_cfg.enabled
    fprintf(['Welch measurement ON for U = %s: %s window, %.0f%% overlap, ' ...
             'segments %s (truth: about one component per record bin).\n'], ...
        mat2str(welch_cfg.U_list), welch_cfg.window, 100*welch_cfg.overlap, ...
        mat2str(welch_cfg.n_segments_list));
end

min_signal_power = 1e-30;
if isfield(settings.noise, 'min_signal_power')
    min_signal_power = double(settings.noise.min_signal_power);
end

%% Output folders
if ~isfolder(paths.data_fp_root), mkdir(paths.data_fp_root); end

diag_dir = fullfile(repo_root, 'diagnostics', '02_solve_forward_problem', ...
    sprintf('03_response_covariances_%s', tag));
if ~isfolder(diag_dir), mkdir(diag_dir); end

%% Sea cases
if ~isfield(wave_forces, 'cases') || isempty(wave_forces.cases)
    error('wave_forces_directional.cases is missing or empty. Run Pipeline 1 Script 9.');
end
sea_cases = wave_forces.cases;
% REVISION 17: append the two-peaked sea; its parts are library cases.
[sea_cases.parts] = deal([]);
lib_names = arrayfun(@(s) local_safe_name(string(s.name)), sea_cases);
parts = bimodal.parts;
pc = struct('sea', {}, 'fraction', {}, 'beta_mean_deg', {}, 'spreading_s', {});
for p = 1:numel(parts)
    k = find(lib_names == parts(p).sea, 1);
    if isempty(k), error('Bimodal part %s is not a library sea state.', parts(p).sea); end
    pc(p).sea = sea_cases(k);
    pc(p).fraction = parts(p).fraction;
    pc(p).beta_mean_deg = parts(p).beta_mean_deg;
    pc(p).spreading_s = parts(p).spreading_s;
end
bm = sea_cases(find(lib_names == parts(1).sea, 1));
bm.name = bimodal.name;
bm.parts = pc;
sea_cases(end+1) = bm;
Nsea = numel(sea_cases);

%% Summary storage
summary = repmat(struct( ...
    'U', [], 'sea_case', "", 'case_type', "", 'sensor_config', "", 'snr_db', [], ...
    'mean_signal_power', [], 'noise_var', [], 'achieved_snr_db', [], ...
    'peak_omega_abs', [], 'peak_f_abs', [], 'peak_response_psd', []), 0, 1);

clean_plot_cache = struct();
noise_plot_done = false;

%% Main loops
for iU = 1:numel(U_list)
    U = U_list(iU);
    f_forward = fullfile(paths.forward_operator_dir, sprintf(paths.forward_operator_file_template, U));

    if ~isfile(f_forward)
        error('Missing directional forward operator for U=%.3g: %s', U, f_forward);
    end

    S = load(f_forward, 'forward');
    if ~isfield(S, 'forward') || ~isstruct(S.forward)
        error('Forward operator file must contain struct forward: %s', f_forward);
    end
    forward = S.forward;

    [omega_abs, f_abs, beta_deg, beta_rad, omega_enc, valid_enc, ...
        H_modal_abs_beta, G_beta_abs, Phi_disp, Phi_strain] = local_unpack_forward(forward);

    [Nw, Nbeta, Nm, ~] = size(H_modal_abs_beta);
    Ny_full = size(Phi_disp,1) + size(Phi_strain,1);

    local_check_grid_compatibility(wave_forces, omega_abs, beta_deg);

    % REVISION 6: FRF tables for the Welch data (exact FRF at any encounter frequency).
    frf_tab = [];
    if (welch_cfg.enabled && any(abs(welch_cfg.U_list - U) < 1e-9)) || ...
            (rz_cfg.enabled && any(arrayfun(@(t) any(abs(t.U_list - U) < 1e-9), rz_cfg.sets)))
        frf_tab = fcn_encounter_frf('tables', forward);
    end

    fprintf('\nLoaded U=%.3g forward operator:\n  %s\n', U, f_forward);
    fprintf('  Grid: Nw=%d, Nbeta=%d, Nm=%d\n', Nw, Nbeta, Nm);

    for icase = 1:Nsea
        sea = sea_cases(icase);
        sea_name = local_safe_name(string(sea.name));
        S_eta = local_get_case_spectrum(sea, omega_abs);   % parts: sum of the scaled parts

        for itype = 1:numel(case_types)
            case_type = case_types(itype);
            if fp03_run_mode == "realizations_only" && ...
                    local_rz_match(rz_cfg, U, sea_name, case_type, NaN) == 0
                continue;
            end

            if isfield(sea, 'parts') && ~isempty(sea.parts) && case_type ~= "multidirectional"
                continue;                              % two-peaked sea: spread only
            end
            if isfield(sea, 'parts') && ~isempty(sea.parts)
                [S_eta_beta, line_power_beta, directional_weights] = local_build_parts_spectrum( ...
                    sea, omega_abs, beta_rad, beta_deg, case_type);
            else
                [S_eta_beta, line_power_beta, directional_weights] = local_build_directional_spectrum( ...
                    S_eta, omega_abs, beta_rad, beta_deg, case_type, beta_mean_deg, spreading_s);
            end

            % Build clean response once per sensor config for this U/sea/case_type.
            base_cases = repmat(struct(), numel(sensor_configs), 1);

            for icfg = 1:numel(sensor_configs)
                cfg = sensor_configs(icfg);
                Ssel = cfg.S;

                if size(Ssel,2) ~= Ny_full
                    error('Sensor matrix column count (%d) does not match full measurement count (%d).', size(Ssel,2), Ny_full);
                end

                fprintf('  Clean PSD: U=%g, sea=%s, case=%s, cfg=%s\n', ...
                    U, sea_name, case_type, string(cfg.name));

                T_sensor_unit = local_build_sensor_unit_operator( ...
                    H_modal_abs_beta, G_beta_abs, omega_enc, valid_enc, Phi_disp, Phi_strain, Ssel);
                Syy_true = local_generate_clean_response_psd(T_sensor_unit, line_power_beta, valid_enc);

                base_cases(icfg).name = string(cfg.name);
                base_cases(icfg).cfg = cfg;
                base_cases(icfg).T_sensor_unit = T_sensor_unit;
                base_cases(icfg).Syy_true = Syy_true;
            end

            % Diagnostic clean response overlay uses first sensor config.
            first_trace_clean = local_trace_psd(base_cases(1).Syy_true);
            clean_plot_cache = local_cache_clean_trace(clean_plot_cache, U, case_type, sea_name, omega_abs, first_trace_clean);

            for isnr = 1:numel(snr_db_list)
                snr_db = snr_db_list(isnr);

                % REVISION 7: extra Welch realisations (MC1 study). Same
                % sea state and noise level as the main file; new random
                % wave record and new noise for every realisation.
                iset = local_rz_match(rz_cfg, U, sea_name, case_type, snr_db);
                if iset > 0
                    seg_list = sort(double(rz_cfg.sets(iset).n_segments_list(:).'));
                    ic1 = rz_cfg.sensor_config_index;
                    b1 = base_cases(ic1);
                    Ny1 = size(b1.Syy_true, 1);
                    sp1 = real(trace(local_integrated_time_covariance(b1.Syy_true))) / max(Ny1, 1);
                    sp1 = max(sp1, min_signal_power);
                    if isinf(snr_db), nv1 = 0; else, nv1 = sp1 / (10^(snr_db/10)); end
                    Ndisp = size(Phi_disp, 1);
                    fm1 = struct('forward', forward, 'tab', frf_tab, 'U', U, ...
                        'Sd', b1.cfg.S(:, 1:Ndisp) * Phi_disp, ...
                        'Ss', b1.cfg.S(:, Ndisp+1:end) * Phi_strain);
                    wcfg_r = welch_cfg;
                    wcfg_r.n_segments_list = seg_list;
                    rng_state = rng;
                    for r = 1:rz_cfg.n
                        out_files = strings(1, numel(seg_list));
                        for iN = 1:numel(seg_list)
                            out_files(iN) = string(fullfile(paths.data_fp_root, sprintf( ...
                                'data_forward_problem_03_response_covariances_%s_U%03.0f_%s_%s_%s_welch%s_r%02d.mat', ...
                                tag, U, sea_name, case_type, local_snr_tag(snr_db), ...
                                local_nr_suffix(seg_list(iN), n_cov_realizations), r)));
                        end
                        if rz_cfg.skip_existing && all(arrayfun(@isfile, out_files))
                            fprintf('    record %d exists (U=%g, %s, %s, SNR=%g): skipped\n', ...
                                r, U, sea_name, case_type, snr_db);
                            continue;
                        end
                        fprintf('    Record %d/%d: U=%g, sea=%s, case=%s, SNR=%g, segments %s\n', ...
                            r, rz_cfg.n, U, sea_name, case_type, snr_db, mat2str(seg_list));
                        rng(double(settings.rng.seed) + 1000*r + round(U), settings.rng.method);
                        Wr = local_welch_measurement(fm1, S_eta, sea, directional_weights, ...
                            beta_rad, case_type, nv1, time_series_settings, wcfg_r, true);
                        for iN = 1:numel(seg_list)
                        er = Wr.est(iN);
                        tc = struct();
                        tc.name = b1.name;
                        tc.cfg = b1.cfg;
                        tc.Syy_measured = er.Syy_measured;
                        tc.Syy = er.Syy_measured;
                        tc.Syy_wave_sample = er.Syy_wave_sample;
                        tc.Ryy_noise_sample = er.Ryy_noise_sample;
                        tc.Ryy_noise = er.Ryy_noise_sample;
                        tc.Ryy_noise_expected = Wr.Ryy_expected_lines;
                        tc.covariance_diagnostics = er.diagnostics;
                        tc.noise_time_variance = nv1;
                        tc.snr_db = snr_db;
                        tc.S_eta_beta = S_eta_beta;
                        tc.line_power_beta = line_power_beta;
                        tc.time_series = Wr.time_series;
                        truth = struct();
                        truth.tag = tag;
                        truth.U = U;
                        truth.sea_case_name = string(sea.name);
                        truth.case_type = case_type;
                        truth.snr_db = snr_db;
                        truth.omega_abs = omega_abs;
                        truth.f_abs = f_abs;
                        truth.beta_deg = beta_deg;
                        truth.beta_rad = beta_rad;
                        truth.omega_enc_abs_beta = omega_enc;
                        truth.valid_enc_abs_beta = valid_enc;
                        truth.S_eta = S_eta;
                        truth.S_eta_beta = S_eta_beta;
                        truth.line_power_beta = line_power_beta;
                        truth.directional_weights = directional_weights;
                        truth.line_omega = Wr.lines;
                        truth.line_frequency_basis = "encounter";
                        truth.E_w_lines = Wr.E_w_lines;
                        truth.E_eta_beta_lines = Wr.E_eta_beta_lines;
                        truth.E_eta_lines = Wr.E_eta_lines;
                        % Only the requested sensor configuration is stored;
                        % pad so that truth_cases(sensor_config_index) is it.
                        truth.truth_cases = repmat(tc, 1, ic1);
                        truth.forward_operator_file = f_forward;
                        truth.sensor_config_file = sensor_file;
                        truth.settings_file = settings_file;
                        truth.meta = struct();
                        truth.meta.noise_model = noise_model;
                        truth.meta.measurement_model = "welch";
                        truth.meta.n_covariance_realizations = seg_list(iN);
                        truth.meta.n_effective_averages = er.diagnostics.n_effective_averages;
                        truth.meta.welch = Wr.info;
                        truth.meta.realization = r;
                        truth.meta.realization_seed = double(settings.rng.seed) + 1000*r + round(U);
                        truth.meta.time_series_settings = time_series_settings;
                        truth.meta.created_utc = datestr(datetime('now','TimeZone','UTC'), 'yyyy-mm-ddTHH:MM:SSZ');
                        out_file = char(out_files(iN));
                        if isfile(out_file), delete(out_file); end
                        save(out_file, 'truth', '-v7.3');
                        fprintf('Saved (record %d, %d segments):\n  %s\n', r, seg_list(iN), out_file);
                        end
                        Tr = local_welch_checks(Wr, [], [], b1.Syy_true, nv1, ...
                            time_series_settings.fs, U, sea_name, case_type, snr_db, ic1);
                        Tr.realization = r * ones(height(Tr), 1);
                        welch_checks = [welch_checks; Tr]; %#ok<AGROW>
                    end
                    rng(rng_state);
                end
                if fp03_run_mode == "realizations_only"
                    continue;
                end
                truth_cases = base_cases;
                est_all = cell(1, numel(truth_cases));
                welch_all = cell(1, numel(truth_cases));
                do_welch = welch_cfg.enabled && any(abs(welch_cfg.U_list - U) < 1e-9);

                for icfg = 1:numel(truth_cases)
                    Syy_true = truth_cases(icfg).Syy_true;
                    Ny = size(Syy_true,1);

                    signal_cov_time = local_integrated_time_covariance(Syy_true);
                    mean_signal_power = real(trace(signal_cov_time)) / max(Ny,1);
                    mean_signal_power = max(mean_signal_power, min_signal_power);

                    if isinf(snr_db)
                        noise_time_variance = 0.0;
                        achieved_snr_db = Inf;
                    else
                        noise_time_variance = mean_signal_power / (10^(snr_db/10));
                        achieved_snr_db = 10*log10(mean_signal_power / max(noise_time_variance, realmin));
                    end

                    [Ryy_noise_expected, noise_psd_omega] = ...
                        local_expected_white_noise_line_covariance( ...
                            noise_time_variance, time_series_settings.fs, omega_abs, Ny);

                    switch noise_model
                        case "finite_realization_frequency_domain"
                            % One estimate per N_r in Nr_list (nested snapshots).
                            est = local_estimate_covariances_from_realizations( ...
                                truth_cases(icfg).T_sensor_unit, line_power_beta, valid_enc, ...
                                Ryy_noise_expected, Nr_list, amplitude_model);
                        case "deterministic_expected_covariance"
                            est = repmat(struct( ...
                                'Syy_measured', Syy_true + Ryy_noise_expected, ...
                                'Syy_wave_sample', Syy_true, ...
                                'Ryy_noise_sample', Ryy_noise_expected, ...
                                'diagnostics', struct('n_realizations', Inf)), 1, numel(Nr_list));
                    end
                    est_all{icfg} = est; %#ok<AGROW>
                    Syy_measured = est(i_default_Nr).Syy_measured;
                    Syy_wave_sample = est(i_default_Nr).Syy_wave_sample;
                    Ryy_noise_sample = est(i_default_Nr).Ryy_noise_sample;
                    covariance_diagnostics = est(i_default_Nr).diagnostics;

                    % REVISION 5: Welch measurement from a long time series
                    % generated from a truth finer than the measurement lines.
                    if do_welch
                        fprintf('    Welch: U=%g, sea=%s, case=%s, SNR=%g, cfg=%d\n', ...
                            U, sea_name, case_type, snr_db, icfg);
                        Ssel_c = truth_cases(icfg).cfg.S;
                        Ndisp = size(Phi_disp, 1);
                        fm = struct('forward', forward, 'tab', frf_tab, 'U', U, ...
                            'Sd', Ssel_c(:, 1:Ndisp) * Phi_disp, ...
                            'Ss', Ssel_c(:, Ndisp+1:end) * Phi_strain);
                        welch_all{icfg} = local_welch_measurement( ...
                            fm, S_eta, sea, directional_weights, beta_rad, case_type, ...
                            noise_time_variance, time_series_settings, welch_cfg, ...
                            local_should_save_time_series(time_series_settings, snr_db, icfg));
                        % Diagnostics: numbers for every data set, a figure for
                        % the first sensor configuration.
                        Tw = local_welch_checks( ...
                            welch_all{icfg}, est, Nr_list, Syy_true, ...
                            noise_time_variance, time_series_settings.fs, U, sea_name, ...
                            case_type, snr_db, icfg);
                        Tw.realization = zeros(height(Tw), 1);
                        welch_checks = [welch_checks; Tw]; %#ok<AGROW>
                        if icfg == 1
                            local_plot_welch_diagnostic(diag_dir, omega_abs, ...
                                welch_all{icfg}, est, Nr_list, Syy_true, ...
                                noise_time_variance, time_series_settings.fs, U, sea_name, ...
                                case_type, snr_db);
                        end
                    end

                    time_series = struct();
                    if local_should_save_time_series(time_series_settings, snr_db, icfg)
                        time_series = local_generate_reference_time_series( ...
                            truth_cases(icfg).T_sensor_unit, line_power_beta, valid_enc, ...
                            omega_enc, noise_time_variance, time_series_settings);
                    end

                    trace_clean = local_trace_psd(Syy_true);
                    [peak_response_psd, ipeak] = max(trace_clean);

                    truth_cases(icfg).Syy_true = Syy_true;
                    truth_cases(icfg).Syy_wave_sample = Syy_wave_sample;
                    truth_cases(icfg).Ryy_noise_expected = Ryy_noise_expected;
                    truth_cases(icfg).Ryy_noise_sample = Ryy_noise_sample;
                    truth_cases(icfg).Ryy_noise = Ryy_noise_sample;
                    truth_cases(icfg).Syy_measured = Syy_measured;
                    truth_cases(icfg).Syy = Syy_measured;
                    truth_cases(icfg).S_eta_beta = S_eta_beta;
                    truth_cases(icfg).line_power_beta = line_power_beta;
                    truth_cases(icfg).snr_db = snr_db;
                    truth_cases(icfg).noise_time_variance = noise_time_variance;
                    truth_cases(icfg).noise_psd_omega = noise_psd_omega;
                    truth_cases(icfg).mean_signal_power = mean_signal_power;
                    truth_cases(icfg).achieved_snr_db = achieved_snr_db;
                    truth_cases(icfg).covariance_diagnostics = covariance_diagnostics;
                    truth_cases(icfg).time_series = time_series;

                    row = struct();
                    row.U = U;
                    row.sea_case = string(sea.name);
                    row.case_type = case_type;
                    row.sensor_config = string(truth_cases(icfg).name);
                    row.snr_db = snr_db;
                    row.mean_signal_power = mean_signal_power;
                    row.noise_var = noise_time_variance;
                    row.achieved_snr_db = achieved_snr_db;
                    row.peak_omega_abs = omega_abs(ipeak);
                    row.peak_f_abs = f_abs(ipeak);
                    row.peak_response_psd = peak_response_psd;
                    summary(end+1,1) = row; %#ok<SAGROW>

                    if ~noise_plot_done && icfg == 1 && iU == 1 && icase == 1 && itype == 1
                        % Save curves for one representative case after the SNR loop below.
                    end
                end

                truth = struct();
                truth.tag = tag;
                truth.U = U;
                truth.sea_case_name = string(sea.name);
                truth.case_type = case_type;
                truth.snr_db = snr_db;
                truth.omega_abs = omega_abs;
                truth.f_abs = f_abs;
                truth.beta_deg = beta_deg;
                truth.beta_rad = beta_rad;
                truth.omega_enc_abs_beta = omega_enc;
                truth.valid_enc_abs_beta = valid_enc;
                truth.S_eta = S_eta;
                truth.S_eta_beta = S_eta_beta;
                truth.line_power_beta = line_power_beta;
                truth.directional_weights = directional_weights;
                truth.truth_cases = truth_cases;
                truth.forward_operator_file = f_forward;
                truth.sensor_config_file = sensor_file;
                truth.settings_file = settings_file;
                truth.wave_forces_file = paths.wave_forces_directional_file;
                truth.meta = struct();
                truth.meta.noise_model = noise_model;
                truth.meta.n_covariance_realizations = n_cov_realizations;
                truth.meta.amplitude_model = amplitude_model;
                truth.meta.time_series_settings = time_series_settings;
                truth.meta.operator_formula = ...
                    'T_sensor_unit(k,j,:) = S*[-omega_enc(k,j)^2*Phi_disp; Phi_strain]*H_modal_abs_beta(k,j,:,:)*G_beta_abs(k,j,:)';
                truth.meta.covariance_formula = ...
                    'Syy_true(:,:,k) = sum_j line_power_beta(k,j)*T(k,j,:)*T(k,j,:)''';
                truth.meta.line_power_definition = ...
                    'line_power_beta = 2*S_eta(omega)*D(beta)*DeltaOmega*DeltaBeta; unidirectional uses one beta bin.';
                truth.meta.created_utc = datestr(datetime('now','TimeZone','UTC'), 'yyyy-mm-ddTHH:MM:SSZ');

                snr_tag = local_snr_tag(snr_db);
                truth_default = truth;

                % Save one file per N_r. Same clean PSD, same noise level and
                % same time series; only the number of averages differs.
                for iN = 1:numel(Nr_list)
                    truth = truth_default;
                    for icfg = 1:numel(truth.truth_cases)
                        e = est_all{icfg}(iN);
                        truth.truth_cases(icfg).Syy_measured = e.Syy_measured;
                        truth.truth_cases(icfg).Syy = e.Syy_measured;
                        truth.truth_cases(icfg).Syy_wave_sample = e.Syy_wave_sample;
                        truth.truth_cases(icfg).Ryy_noise_sample = e.Ryy_noise_sample;
                        truth.truth_cases(icfg).Ryy_noise = e.Ryy_noise_sample;
                        truth.truth_cases(icfg).covariance_diagnostics = e.diagnostics;
                    end
                    truth.meta.n_covariance_realizations = Nr_list(iN);

                    out_file = fullfile(paths.data_fp_root, sprintf( ...
                        'data_forward_problem_03_response_covariances_%s_U%03.0f_%s_%s_%s%s.mat', ...
                        tag, U, sea_name, case_type, snr_tag, ...
                        local_nr_suffix(Nr_list(iN), n_cov_realizations)));

                    if isfile(out_file), delete(out_file); end
                    save(out_file, 'truth', '-v7.3');
                    fprintf('Saved:\n  %s\n', out_file);
                end
                truth = truth_default;

                % REVISION 5: Welch data sets, one file per number of segments.
                if do_welch
                    for iN = 1:numel(welch_cfg.n_segments_list)
                        truth = truth_default;
                        % REVISION 6: Welch lines are ENCOUNTER frequencies (equal to
                        % omega_abs at U = 0). The truth on these lines is the
                        % encounter-domain spectrum E(omega_e, beta), averaged over
                        % each line band; S dw = E dw_e (energy conserved).
                        W1 = welch_all{1};
                        truth.line_omega = W1.lines;
                        truth.line_frequency_basis = "encounter";
                        truth.E_w_lines = W1.E_w_lines;
                        truth.E_eta_beta_lines = W1.E_eta_beta_lines;
                        truth.E_eta_lines = W1.E_eta_lines;
                        for icfg = 1:numel(truth.truth_cases)
                            Wc = welch_all{icfg};
                            e = Wc.est(iN);
                            truth.truth_cases(icfg).Syy_measured = e.Syy_measured;
                            truth.truth_cases(icfg).Syy = e.Syy_measured;
                            truth.truth_cases(icfg).Syy_wave_sample = e.Syy_wave_sample;
                            truth.truth_cases(icfg).Ryy_noise_sample = e.Ryy_noise_sample;
                            truth.truth_cases(icfg).Ryy_noise = e.Ryy_noise_sample;
                            truth.truth_cases(icfg).covariance_diagnostics = e.diagnostics;
                            truth.truth_cases(icfg).Ryy_noise_expected = Wc.Ryy_expected_lines;
                            if ~isempty(fieldnames(Wc.time_series))
                                truth.truth_cases(icfg).time_series = Wc.time_series;
                            end
                        end
                        truth.meta.measurement_model = "welch";
                        truth.meta.n_covariance_realizations = welch_cfg.n_segments_list(iN);
                        truth.meta.n_effective_averages = welch_all{1}.est(iN).diagnostics.n_effective_averages;
                        truth.meta.welch = welch_all{1}.info;
                        out_file = fullfile(paths.data_fp_root, sprintf( ...
                            'data_forward_problem_03_response_covariances_%s_U%03.0f_%s_%s_%s_welch%s.mat', ...
                            tag, U, sea_name, case_type, snr_tag, ...
                            local_nr_suffix(welch_cfg.n_segments_list(iN), n_cov_realizations)));
                        if isfile(out_file), delete(out_file); end
                        save(out_file, 'truth', '-v7.3');
                        fprintf('Saved (Welch):\n  %s\n', out_file);
                    end
                    truth = truth_default;
                end

                % Representative noise diagnostic: first speed, first sea, first case type, first config.
                if ~noise_plot_done && iU == 1 && icase == 1 && itype == 1
                    local_plot_noise_diagnostic(diag_dir, omega_abs, truth_cases(1).Syy_true, ...
                        truth_cases(1).Syy_measured, snr_db, U, sea_name, case_type, string(truth_cases(1).name));
                    if isnr == numel(snr_db_list)
                        noise_plot_done = true;
                    end
                end
            end
        end
    end
end

%% Diagnostics and summary
summary_file = fullfile(paths.data_fp_root, sprintf('data_forward_problem_03_summary_%s.mat', tag));
if fp03_run_mode == "all"
    if isfile(summary_file), delete(summary_file); end
    save(summary_file, 'summary', 'settings_file', 'sensor_file', '-v7.3');
    local_write_clean_overlay_plots(diag_dir, clean_plot_cache);
    local_plot_summary_peak_response(diag_dir, summary);
    local_plot_noise_summary(diag_dir, summary);
end
if ~isempty(welch_checks)
    if fp03_run_mode == "all"
        checks_file = fullfile(diag_dir, 'FP03_welch_checks.csv');
    else
        checks_file = fullfile(diag_dir, 'FP03_welch_checks_realizations.csv');
    end
    writetable(welch_checks, checks_file);
    fprintf('\nWelch checks (ratios: 1 = matches the band-averaged truth):\n');
    disp(welch_checks(:, {'U', 'sea', 'case_type', 'snr_db', 'config', 'realization', ...
        'n_segments', 'energy_ratio', 'peak_ratio', 'tail_ratio', 'noise_ratio', ...
        'snapshot_energy_ratio'}));
    if any(welch_checks.realization > 0)
        R = welch_checks(welch_checks.realization > 0, :);
        fprintf(['Realisations: energy ratio %.3f +- %.3f, peak ratio %.3f +- %.3f ' ...
                 '(n = %d)\n'], mean(R.energy_ratio), std(R.energy_ratio), ...
            mean(R.peak_ratio), std(R.peak_ratio), height(R));
    end
end

fprintf('\nFP03 complete.\n');
fprintf('Summary saved:\n  %s\n', summary_file);
fprintf('Diagnostics saved to:\n  %s\n', diag_dir);

%% Local helpers

function tag = local_snr_tag(snr_db)
    if isinf(snr_db)
        tag = 'SNRinf';
    else
        tag = sprintf('SNR%03.0fdB', snr_db);
    end
end

function name = local_safe_name(name)
    name = string(name);
    name = regexprep(name, '[^A-Za-z0-9_\-]', '_');
end

function [omega_abs, f_abs, beta_deg, beta_rad, omega_enc, valid_enc, H_modal_abs_beta, G_beta_abs, Phi_disp, Phi_strain] = local_unpack_forward(forward)
    omega_abs = double(forward.omega_abs(:));
    if isfield(forward, 'f_abs')
        f_abs = double(forward.f_abs(:));
    else
        f_abs = omega_abs/(2*pi);
    end
    beta_deg = double(forward.beta_deg(:).');
    if isfield(forward, 'beta_rad')
        beta_rad = double(forward.beta_rad(:).');
    else
        beta_rad = deg2rad(beta_deg);
    end

    if isfield(forward, 'omega_enc_abs_beta')
        omega_enc = double(forward.omega_enc_abs_beta);
    elseif isfield(forward, 'omega_enc')
        omega_enc = double(forward.omega_enc);
    else
        error('forward must contain omega_enc_abs_beta or omega_enc.');
    end

    if isfield(forward, 'valid_enc_abs_beta')
        valid_enc = logical(forward.valid_enc_abs_beta);
    elseif isfield(forward, 'valid_enc')
        valid_enc = logical(forward.valid_enc);
    else
        error('forward must contain valid_enc_abs_beta or valid_enc.');
    end

    if isfield(forward, 'H_modal_abs_beta')
        H_modal_abs_beta = forward.H_modal_abs_beta;
    elseif isfield(forward, 'H_modal_enc')
        H_modal_abs_beta = forward.H_modal_enc;
    else
        error('forward must contain H_modal_abs_beta or H_modal_enc.');
    end
    H_modal_abs_beta = complex(double(real(H_modal_abs_beta)), double(imag(H_modal_abs_beta)));

    if ~isfield(forward, 'G_beta_abs')
        error('forward must contain G_beta_abs.');
    end
    G_beta_abs = complex(double(real(forward.G_beta_abs)), double(imag(forward.G_beta_abs)));

    Phi_disp = double(forward.Phi_disp);
    Phi_strain = double(forward.Phi_strain);

    [Nw, Nbeta, Nm, Nm2] = size(H_modal_abs_beta);
    if Nm ~= Nm2
        error('H_modal_abs_beta must have size [Nw x Nbeta x Nm x Nm].');
    end
    if ~isequal(size(G_beta_abs), [Nw, Nbeta, Nm])
        error('G_beta_abs size mismatch. Expected [%d %d %d], got %s.', Nw, Nbeta, Nm, mat2str(size(G_beta_abs)));
    end
    if ~isequal(size(omega_enc), [Nw, Nbeta]) || ~isequal(size(valid_enc), [Nw, Nbeta])
        error('omega_enc/valid_enc size mismatch with H_modal grid.');
    end
end

function local_check_grid_compatibility(wave_forces, omega_abs, beta_deg)
    if isfield(wave_forces, 'omega_abs')
        om = double(wave_forces.omega_abs(:));
        if numel(om) ~= numel(omega_abs) || max(abs(om - omega_abs)) > 1e-10
            error('wave_forces_directional.omega_abs does not match forward.omega_abs.');
        end
    end
    if isfield(wave_forces, 'beta_deg')
        bd = double(wave_forces.beta_deg(:).');
        if numel(bd) ~= numel(beta_deg) || max(abs(bd - beta_deg)) > 1e-10
            error('wave_forces_directional.beta_deg does not match forward.beta_deg.');
        end
    end
end

function S_eta = local_get_case_spectrum(sea, omega_abs)
    if isfield(sea, 'parts') && ~isempty(sea.parts)
        S_eta = zeros(numel(omega_abs), 1);
        for p = 1:numel(sea.parts)
            S_eta = S_eta + sea.parts(p).fraction * ...
                local_get_case_spectrum(sea.parts(p).sea, omega_abs);
        end
        return
    end
    if isfield(sea, 'S_eta') && numel(sea.S_eta) == numel(omega_abs)
        S_eta = double(sea.S_eta(:));
    elseif isfield(sea, 'S_eta_abs') && isfield(sea, 'omega_abs')
        S_eta = interp1(double(sea.omega_abs(:)), double(sea.S_eta_abs(:)), omega_abs(:), 'pchip', 0.0);
    else
        error('Sea case %s must contain S_eta on the FP grid or omega_abs/S_eta_abs.', string(sea.name));
    end
    S_eta = max(S_eta(:), 0.0);
end

function [S_eta_beta, line_power_beta, weights] = local_build_parts_spectrum(sea, omega_abs, beta_rad, beta_deg, case_type)
    % REVISION 17: sum of independent separable parts S_p(omega) D_p(beta).
    if lower(string(case_type)) ~= "multidirectional"
        error('A sea with parts is defined for multidirectional cases only.');
    end
    S_eta_beta = 0; line_power_beta = 0; weights = zeros(1, numel(beta_deg));
    for p = 1:numel(sea.parts)
        P = sea.parts(p);
        Sp = P.fraction * local_get_case_spectrum(P.sea, omega_abs);
        [a, b, w] = local_build_directional_spectrum(Sp, omega_abs, beta_rad, beta_deg, ...
            case_type, P.beta_mean_deg, P.spreading_s);
        S_eta_beta = S_eta_beta + a; line_power_beta = line_power_beta + b;
        weights = weights + P.fraction * w;            % for the record only
    end
end

function [S_eta_beta, line_power_beta, weights] = local_build_directional_spectrum(S_eta, omega_abs, beta_rad, beta_deg, case_type, beta_mean_deg, spread_s)
    S_eta = S_eta(:);
    omega_abs = omega_abs(:);
    beta_rad = beta_rad(:).';
    beta_deg = beta_deg(:).';

    Nw = numel(omega_abs);
    Nb = numel(beta_rad);
    domega = local_grid_spacing(omega_abs);
    dbeta = local_grid_spacing(beta_rad(:));
    dbeta = dbeta(:).';

    weights = zeros(1, Nb);

    switch lower(char(case_type))
        case 'unidirectional'
            [~, j0] = min(abs(beta_deg - beta_mean_deg));
            weights(j0) = 1.0;
            S_eta_beta = zeros(Nw, Nb);
            S_eta_beta(:,j0) = S_eta(:) ./ max(dbeta(j0), realmin);
            line_power_beta = zeros(Nw, Nb);
            line_power_beta(:,j0) = 2.0 .* S_eta(:) .* domega(:);

        case 'multidirectional'
            beta0 = deg2rad(beta_mean_deg);
            theta = angle(exp(1i*(beta_rad - beta0)));
            D = cos(theta/2).^(2*spread_s);
            D = max(D, 0.0);
            area = sum(D(:).' .* dbeta);
            if ~(isfinite(area) && area > 0)
                error('Directional spreading normalization failed.');
            end
            D = D ./ area;             % density, integral approximately 1
            weights = D .* dbeta;      % discrete bin weights, sum approximately 1
            weights = weights ./ sum(weights);

            S_eta_beta = S_eta(:) .* D;
            line_power_beta = zeros(Nw, Nb);
            for j = 1:Nb
                line_power_beta(:,j) = 2.0 .* S_eta(:) .* domega(:) .* D(j) .* dbeta(j);
            end

        otherwise
            error('Unknown case_type: %s', string(case_type));
    end
end

function dx = local_grid_spacing(x)
    x = x(:);
    n = numel(x);
    if n == 1
        dx = 1.0;
        return;
    end
    dx = zeros(n,1);
    dx(1) = x(2) - x(1);
    dx(end) = x(end) - x(end-1);
    if n > 2
        dx(2:end-1) = 0.5 .* (x(3:end) - x(1:end-2));
    end
    dx = abs(dx);
end

function T_sensor_unit = local_build_sensor_unit_operator(H_modal_abs_beta, G_beta_abs, omega_enc, valid_enc, Phi_disp, Phi_strain, Ssel)
    [Nw, Nbeta, Nm, ~] = size(H_modal_abs_beta);
    Ny = size(Ssel,1);
    T_sensor_unit = complex(zeros(Nw, Nbeta, Ny), 0.0);

    for k = 1:Nw
        for jb = 1:Nbeta
            if ~valid_enc(k,jb), continue; end
            om = omega_enc(k,jb);
            Hkj = squeeze(H_modal_abs_beta(k,jb,:,:));
            Gkj = squeeze(G_beta_abs(k,jb,:));
            q_unit = Hkj * Gkj;
            if numel(q_unit) ~= Nm
                error('Unexpected modal response vector size.');
            end
            full_vec = [(-om^2) * (Phi_disp * q_unit); Phi_strain * q_unit];
            T_sensor_unit(k,jb,:) = Ssel * full_vec;
        end
    end
end

function Syy_true = local_generate_clean_response_psd(T_sensor_unit, line_power_beta, valid_enc)
    [Nw, Nbeta, Ny] = size(T_sensor_unit);
    if ~isequal(size(line_power_beta), [Nw, Nbeta])
        error('line_power_beta size mismatch.');
    end

    Syy_true = complex(zeros(Ny, Ny, Nw), 0.0);
    for k = 1:Nw
        for jb = 1:Nbeta
            if ~valid_enc(k,jb), continue; end
            w = line_power_beta(k,jb);
            if w == 0, continue; end
            t = squeeze(T_sensor_unit(k,jb,:));
            Syy_true(:,:,k) = Syy_true(:,:,k) + w * (t * t');
        end
    end
end

function Ctime = local_integrated_time_covariance(Syy_line)
    Ctime = 0.5 .* sum(Syy_line, 3);
    Ctime = (Ctime + Ctime') ./ 2;
end

function [Ryy_expected, Snoise_omega] = local_expected_white_noise_line_covariance(noise_time_variance, fs, omega_abs, Ny)
    domega = local_grid_spacing(omega_abs);
    Snoise_omega = noise_time_variance / (pi * fs);
    Nw = numel(omega_abs);
    Ryy_expected = complex(zeros(Ny, Ny, Nw), 0.0);
    for k = 1:Nw
        Ryy_expected(:,:,k) = (2 * Snoise_omega * domega(k)) .* eye(Ny);
    end
end

function est = local_estimate_covariances_from_realizations(T_sensor_unit, line_power_beta, valid_enc, Ryy_noise_expected, Nr_list, amplitude_model)
    % Sample cross-spectra from Nr frequency-domain snapshots per line:
    %   y_r = sum_j sqrt(p_kj) exp(i*phi_rj) T_kj + v_r,   S_hat = (1/Nr) sum_r y_r y_r^H.
    % Each snapshot is one Welch segment in the idealised limit (no window,
    % no leakage, independent segments). Snapshots are drawn once up to
    % max(Nr_list); the estimate for each Nr uses the first Nr snapshots.
    Nr_list = sort(double(Nr_list(:).'));
    Nr_max = Nr_list(end);
    [Nw, Nbeta, Ny] = size(T_sensor_unit);
    Sm = complex(zeros(Ny, Ny, Nw), 0.0);
    Sw = Sm; Rn = Sm;
    Lnoise = cell(Nw,1);
    for k = 1:Nw
        Lnoise{k} = local_psd_factor(Ryy_noise_expected(:,:,k));
    end
    est = repmat(struct('Syy_measured', [], 'Syy_wave_sample', [], ...
        'Ryy_noise_sample', [], 'diagnostics', []), 1, numel(Nr_list));
    iN = 1;
    for r = 1:Nr_max
        for k = 1:Nw
            y_wave = complex(zeros(Ny,1),0.0);
            for jb = 1:Nbeta
                if ~valid_enc(k,jb), continue; end
                p = line_power_beta(k,jb);
                if ~(isfinite(p) && p > 0), continue; end
                if amplitude_model == "gaussian"
                    a = sqrt(p) * (randn + 1i*randn) / sqrt(2);   % E|a|^2 = p
                else
                    a = sqrt(p) * exp(1i*2*pi*rand);
                end
                t = squeeze(T_sensor_unit(k,jb,:));
                y_wave = y_wave + t(:).*a;
            end
            z = (randn(Ny,1)+1i*randn(Ny,1))/sqrt(2);
            v = Lnoise{k}*z;
            y = y_wave + v;
            Sw(:,:,k) = Sw(:,:,k) + y_wave*y_wave';
            Rn(:,:,k) = Rn(:,:,k) + v*v';
            Sm(:,:,k) = Sm(:,:,k) + y*y';
        end
        while iN <= numel(Nr_list) && r == Nr_list(iN)
            est(iN).Syy_measured = Sm / r;
            est(iN).Syy_wave_sample = Sw / r;
            est(iN).Ryy_noise_sample = Rn / r;
            est(iN).diagnostics = struct( ...
                'n_realizations', r, ...
                'relative_noise_covariance_error', ...
                local_relative_covariance_error(Rn / r, Ryy_noise_expected));
            iN = iN + 1;
        end
    end
end

function W = local_welch_measurement(fm, S_eta_line, sea, dir_weights, beta_rad, ...
    case_type, noise_var, ts_cfg, wcfg, save_ts)
    % REVISION 6: realistic measurement at any forward speed (head to beam seas).
    %  Measurement lines: ENCOUNTER frequencies with the same spacing as the
    %    absolute grid, from omega_abs(1) up to the highest encounter
    %    frequency of the active headings (capped at wcfg.omega_e_max).
    %    At U = 0 the lines are exactly omega_abs.
    %  Truth: one Gaussian wave component per FFT bin of the whole record, in
    %    ENCOUNTER frequency (spacing d = 2*pi/T_rec, about 50 per line), for
    %    every active heading. Each component has absolute frequency
    %    omega(omega_e, beta) and variance 2 S(omega) w_j d / J, where
    %    J = d omega_e / d omega (energy conservation, S dw = E dw_e).
    %  Response: T = P(omega_e) H(omega_e) G(omega, beta), with H rebuilt
    %    exactly at omega_e (fcn_encounter_frf) and G interpolated in omega.
    %  Record by inverse FFT, white noise, Welch (Hann, overlap) at the lines.
    fw = fm.forward;
    om = double(fw.omega_abs(:));
    Nw = numel(om);
    G = fw.G_beta_abs;                                 % [Nw x Nb x Nm]
    [~, Nb, Nm] = size(G);
    Ny = size(fm.Sd, 1);
    fs = double(ts_cfg.fs);
    dw = mean(diff(om));
    % REVISION 17: independent sources (one for an ordinary sea; one per part
    % for a two-peaked sea), each with its own spectrum and heading weights.
    src = struct('sea', {}, 'S_line', {}, 'w', {});
    if isfield(sea, 'parts') && ~isempty(sea.parts)
        for p = 1:numel(sea.parts)
            P = sea.parts(p);
            Sp = P.fraction * local_get_case_spectrum(P.sea, om);
            [~, ~, wp] = local_build_directional_spectrum(Sp, om, beta_rad, rad2deg(beta_rad), ...
                "multidirectional", P.beta_mean_deg, P.spreading_s);
            src(p).sea = P.sea; src(p).S_line = Sp; src(p).w = wp;
        end
    else
        src(1).sea = sea; src(1).S_line = S_eta_line; src(1).w = dir_weights;
    end
    jd = find(dir_weights(:).' > 0);                   % active headings (all sources)
    for p = 1:numel(src), jd = union(jd, find(src(p).w(:).' > 0)); end
    wj = dir_weights(jd);

    % ---- measurement lines (encounter) -----------------------------------
    if abs(fm.U) < 1e-12
        lines = om;
    else
        we_max = max(max(double(fw.omega_enc_abs_beta(:, jd))));
        if isfield(wcfg, 'omega_e_max') && ~isempty(wcfg.omega_e_max)
            we_max = min(we_max, double(wcfg.omega_e_max));
        end
        nl = floor((we_max - om(1))/dw + 1e-9) + 1;
        lines = om(1) + (0:nl-1).' * dw;
    end
    Nl = numel(lines);
    dw_line = dw * ones(Nl, 1);

    % ---- record and component grid ----------------------------------------
    L = round(2*pi*fs/dw);
    hop = round(L*(1 - wcfg.overlap));
    Nseg_list = sort(double(wcfg.n_segments_list(:).'));
    Nmax = Nseg_list(end);
    Nt = L + (Nmax - 1)*hop;
    Nt = Nt + mod(Nt, 2);
    d_rec = 2*pi*fs/Nt;
    n_c = (ceil((lines(1) - dw/2)/d_rec) : floor((lines(end) + dw/2)/d_rec)).';
    we_c = n_c * d_rec;                                % encounter frequencies
    band = min(max(round((we_c - lines(1))/dw) + 1, 1), Nl);
    nb_count = accumarray(band, 1, [Nl 1]);

    H_c = fcn_encounter_frf('frf', fm.tab, we_c);       % [Nc x Nm x Nm]
    H_l = fcn_encounter_frf('frf', fm.tab, lines);      % [Nl x Nm x Nm]

    C = complex(zeros(numel(we_c), Ny), 0);
    E_w = zeros(Nl, Nb);                               % band-averaged S w_j / J
    T_lines = complex(zeros(Nl, Nb, Ny), 0);
    for ii = 1:numel(jd)
        j = jd(ii);
        % components of this heading
        r = fcn_encounter_frf('absolute', fw, j, we_c);
        w_c = r{1}; J = r{2};
        in = w_c >= om(1) - dw/2 & w_c <= om(end) + dw/2;
        Tj = local_sensor_transfer(H_c(in, :, :), G(:, j, :), om, w_c(in), we_c(in), fm);
        for p = 1:numel(src)                           % independent sources add
            wpj = src(p).w(j);
            if wpj <= 0, continue; end
            S_c = zeros(size(w_c));
            S_c(in) = local_fine_spectrum(src(p).sea, om, src(p).S_line, w_c(in));
            v = 2 * S_c(in) * wpj * d_rec ./ J(in);
            a = sqrt(v) .* (randn(nnz(in), 1) + 1i*randn(nnz(in), 1)) / sqrt(2);
            C(in, :) = C(in, :) + a .* Tj;
            e = zeros(size(w_c)); e(in) = S_c(in) * wpj ./ J(in);
            E_w(:, j) = E_w(:, j) + accumarray(band, e, [Nl 1]) ./ max(nb_count, 1);
        end
        % transfer at the line centres (for the diagnostics)
        rl = fcn_encounter_frf('absolute', fw, j, lines);
        inl = rl{1} >= om(1) & rl{1} <= om(end);
        T_lines(inl, j, :) = reshape(local_sensor_transfer(H_l(inl, :, :), G(:, j, :), ...
            om, rl{1}(inl), lines(inl), fm), nnz(inl), 1, Ny);
    end

    % ---- time series ------------------------------------------------------
    Y = complex(zeros(Nt, Ny), 0);
    Y(n_c + 1, :) = C;
    y_wave = real(Nt * ifft(Y, [], 1));
    y_noise = sqrt(max(noise_var, 0)) * randn(Nt, Ny);

    % ---- Welch at the lines -------------------------------------------------
    win = 0.5 - 0.5*cos(2*pi*(0:L-1).'/L);
    if string(wcfg.window) == "rectangular", win = ones(L, 1); end
    Ewin = win .* exp(-1i * ((0:L-1).'/fs) * lines.');
    dw_bin = 2*pi*fs/L;
    scale = 4 / (L * sum(win.^2)) .* (dw_line / dw_bin);
    Am = complex(zeros(Ny, Ny, Nl), 0); Aw = Am; An = Am;
    est = repmat(struct('Syy_measured', [], 'Syy_wave_sample', [], ...
        'Ryy_noise_sample', [], 'diagnostics', []), 1, numel(Nseg_list));
    rho_ov = local_window_overlap_correlation(win, hop);
    iN = 1;
    for sgm = 1:Nmax
        idx = (sgm-1)*hop + (1:L);
        Xw = (Ewin.' * y_wave(idx, :)).';
        Xn = (Ewin.' * y_noise(idx, :)).';
        Xm = Xw + Xn;
        for k = 1:Nl
            Am(:,:,k) = Am(:,:,k) + Xm(:,k) * Xm(:,k)';
            Aw(:,:,k) = Aw(:,:,k) + Xw(:,k) * Xw(:,k)';
            An(:,:,k) = An(:,:,k) + Xn(:,k) * Xn(:,k)';
        end
        while iN <= numel(Nseg_list) && sgm == Nseg_list(iN)
            sc = reshape(scale / sgm, 1, 1, Nl);
            est(iN).Syy_measured = Am .* sc;
            est(iN).Syy_wave_sample = Aw .* sc;
            est(iN).Ryy_noise_sample = An .* sc;
            est(iN).diagnostics = struct('n_realizations', sgm, 'n_segments', sgm, ...
                'n_effective_averages', sgm / (1 + 2*rho_ov^2), ...
                'record_duration_s', (L + (sgm-1)*hop)/fs);
            iN = iN + 1;
        end
    end

    % ---- truth on the lines ---------------------------------------------------
    dbeta = local_grid_spacing(beta_rad(:)).';
    W = struct();
    W.est = est;
    W.lines = lines;
    W.E_w_lines = E_w;                                 % line power = 2 E_w dw
    W.line_power_lines = 2 * E_w .* dw_line;
    if lower(string(case_type)) == "unidirectional"
        W.E_eta_lines = E_w(:, jd(1)) / wj(1);          % 1-D density E(omega_e)
        W.E_eta_beta_lines = zeros(Nl, Nb);
        W.E_eta_beta_lines(:, jd(1)) = W.E_eta_lines / dbeta(jd(1));
    else
        W.E_eta_beta_lines = E_w ./ dbeta;              % E(omega_e) D(beta)
        W.E_eta_lines = sum(E_w, 2);
    end
    W.T_lines = T_lines;
    W.Ryy_expected_lines = local_expected_white_noise_line_covariance(noise_var, fs, lines, Ny);
    W.info = struct('fs', fs, 'segment_samples', L, 'segment_duration_s', L/fs, ...
        'hop_samples', hop, 'overlap', wcfg.overlap, 'window', string(wcfg.window), ...
        'record_samples', Nt, 'record_duration_s', Nt/fs, ...
        'component_spacing_rad_s', d_rec, 'n_components', numel(we_c), ...
        'components_per_line', dw/d_rec, 'n_lines', Nl, ...
        'line_frequency_basis', "encounter", ...
        'note', "Truth: one Gaussian component per record FFT bin (encounter frequency) and heading; Welch at the lines.");
    W.time_series = struct();
    if save_ts
        nts = min(Nt, floor(double(ts_cfg.duration_s)*fs) + 1);
        ts = struct();
        ts.fs = fs; ts.t = (0:nts-1).'/fs; ts.duration_s = (nts-1)/fs;
        ts.n_realizations = 1; ts.measurement_order = "time x channel x realization";
        ts.noise_time_variance_true = noise_var;
        ts.frequency_basis = "encounter";
        ts.source = "first part of the Welch record";
        ts.y_measured = y_wave(1:nts, :) + y_noise(1:nts, :);
        if isfield(ts_cfg, 'store_components') && ts_cfg.store_components
            ts.y_wave = y_wave(1:nts, :); ts.y_noise = y_noise(1:nts, :);
        end
        W.time_series = ts;
    end
end

function T = local_sensor_transfer(Hq, Gj, om, w_abs, w_enc, fm)
    % T(q,:) = Sd * (-w_e^2 q) + Ss * q,  q = H(w_e) G(w, beta_j).
    Nm = size(Hq, 2);
    Gr = reshape(Gj, numel(om), Nm);
    wq = min(max(w_abs(:), om(1)), om(end));
    Gq = interp1(om, real(Gr), wq, 'makima') + 1i*interp1(om, imag(Gr), wq, 'makima');
    q = sum(Hq .* reshape(Gq, [], 1, Nm), 3);          % [n x Nm]
    T = -(w_enc(:).^2) .* (q * fm.Sd.') + q * fm.Ss.';
end

function S_c = local_fine_spectrum(sea, omega_line, S_line, w_c)
    % The sea spectrum at the fine component frequencies. JONSWAP from the
    % sea parameters when available (scaled to match the line values),
    % otherwise shape-preserving interpolation of the line values.
    S_line = S_line(:);
    if isfield(sea, 'Hs') && isfield(sea, 'Tp') && isfield(sea, 'gamma')
        g = 9.81;
        shp = @(w) local_jonswap_shape(w, double(sea.Tp), double(sea.gamma), g);
        ref = shp(omega_line);
        ok = S_line > 0 & ref > 0;
        if ~any(ok), S_c = zeros(size(w_c(:))); return; end
        alpha = median(S_line(ok) ./ ref(ok));
        S_c = alpha * shp(w_c);
    else
        S_c = interp1(omega_line, S_line, min(max(w_c, omega_line(1)), omega_line(end)), 'pchip');
    end
    S_c = max(S_c(:), 0);
end

function s = local_jonswap_shape(w, Tp, gamma, g)
    w = max(w(:), 1e-12);
    wp = 2*pi/Tp;
    sig = 0.09*ones(size(w)); sig(w <= wp) = 0.07;
    r = exp(-((w./wp - 1).^2) ./ (2*sig.^2));
    s = (g^2) .* w.^(-5) .* exp(-(5/4)*(wp./w).^4) .* gamma.^r;
end

function rho = local_window_overlap_correlation(win, hop)
    % Correlation between the estimates of two segments shifted by hop
    % (white-noise approximation): (sum w(n) w(n+hop))^2 / (sum w^2)^2.
    L = numel(win);
    if hop >= L, rho = 0; return; end
    rho = sum(win(1:L-hop) .* win(1+hop:L)) / sum(win.^2);
end

function iset = local_rz_match(rz, U, sea_name, case_type, snr_db)
    % Index of the first record set that contains (U, sea, case type, SNR);
    % 0 if none. snr_db = NaN skips the SNR test.
    iset = 0;
    if ~rz.enabled, return; end
    for k = 1:numel(rz.sets)
        t = rz.sets(k);
        tf = any(abs(double(t.U_list) - U) < 1e-9) && ...
            any(string(t.sea_names) == string(sea_name)) && ...
            any(string(t.case_types) == string(case_type));
        if tf && ~isnan(snr_db)
            tf = any(abs(double(t.snr_list) - snr_db) < 1e-9);
        end
        if tf, iset = k; return; end
    end
end

function s = local_nr_suffix(Nr, Nr_default)
    % Default N_r keeps the original file name; others get _Nr###.
    if Nr == Nr_default
        s = '';
    else
        s = sprintf('_Nr%03d', round(Nr));
    end
end

function L = local_psd_factor(C)
    C=(C+C')/2;
    [V,D]=eig(C,'vector');
    D=max(real(D),0);
    L=V*diag(sqrt(D));
end

function e = local_relative_covariance_error(A,B)
    num=0; den=0;
    for k=1:size(A,3)
        num=num+norm(A(:,:,k)-B(:,:,k),'fro')^2;
        den=den+norm(B(:,:,k),'fro')^2;
    end
    e=sqrt(num/max(den,eps));
end

function tf = local_should_save_time_series(settings_ts, snr_db, icfg)
    tf = settings_ts.enabled && any(icfg == settings_ts.sensor_config_indices);
    if ~tf, return; end
    requested = double(settings_ts.save_snr_db(:));
    if isinf(snr_db)
        tf = any(isinf(requested));
    else
        tf = any(abs(requested-snr_db) <= 1e-10*max(1,abs(snr_db)));
    end
end

function ts = local_generate_reference_time_series(T_sensor_unit, line_power_beta, valid_enc, omega_enc, noise_time_variance, settings_ts)
    % REVISION: every wave component (k, j) now oscillates at its own
    % ENCOUNTER frequency omega_enc(k, j), which is what a sensor on the
    % moving structure records. Previously all directions of line k used the
    % absolute frequency omega_abs(k). At U = 0 both are identical.
    % The amplitudes and random phases are unchanged:
    %   y(t) = Re( sum_{k,j} T_kj * sqrt(p_kj) * exp(i*phi_kj) * exp(i*omega_enc(k,j)*t) ).
    fs=double(settings_ts.fs);
    Nt=floor(double(settings_ts.duration_s)*fs)+1;
    t=(0:Nt-1)'/fs;
    nsave=double(settings_ts.n_saved_realizations);
    [Nw,Nbeta,Ny]=size(T_sensor_unit);

    % Active components and their encounter frequencies (same for every realisation).
    [kk_all, jj_all] = ndgrid(1:Nw, 1:Nbeta);
    p_all = line_power_beta(:);
    active = valid_enc(:) & isfinite(p_all) & (p_all > 0) & isfinite(omega_enc(:));
    k_act = kk_all(active); j_act = jj_all(active);
    w_act = omega_enc(active);
    amp_act = sqrt(p_all(active));
    n_act = numel(k_act);
    T_act = complex(zeros(Ny, n_act), 0.0);
    for c = 1:n_act
        T_act(:,c) = reshape(T_sensor_unit(k_act(c), j_act(c), :), Ny, 1);
    end

    yw=zeros(Nt,Ny,nsave); yn=zeros(Nt,Ny,nsave); ym=zeros(Nt,Ny,nsave);
    chunk=256;
    for r=1:nsave
        a = amp_act .* exp(1i*2*pi*rand(n_act,1));        % random phase per component
        C = T_act .* a.';                                    % [Ny x n_act]
        y_wave=zeros(Nt,Ny);
        for c0=1:chunk:n_act
            cc=c0:min(c0+chunk-1,n_act);
            E=exp(1i*(t*w_act(cc).'));
            y_wave=y_wave+real(E*C(:,cc).');
        end
        y_noise=sqrt(max(noise_time_variance,0))*randn(Nt,Ny);
        yw(:,:,r)=y_wave; yn(:,:,r)=y_noise; ym(:,:,r)=y_wave+y_noise;
    end
    ts=struct(); ts.fs=fs; ts.t=t; ts.duration_s=settings_ts.duration_s;
    ts.n_realizations=nsave; ts.measurement_order="time x channel x realization";
    ts.noise_time_variance_true=noise_time_variance;
    ts.frequency_basis="encounter";
    if settings_ts.store_components
        ts.y_wave=yw; ts.y_noise=yn;
    end
    ts.y_measured=ym;
end

function p = local_mean_response_power(Syy)
    Nw = size(Syy,3);
    Ny = size(Syy,1);
    vals = zeros(Nw,1);
    for k = 1:Nw
        vals(k) = real(trace(Syy(:,:,k))) ./ max(Ny,1);
    end
    p = mean(vals);
end

function y = local_trace_psd(Syy)
    Nw = size(Syy,3);
    Ny = size(Syy,1);
    y = zeros(Nw,1);
    for k = 1:Nw
        y(k) = real(trace(Syy(:,:,k))) ./ max(Ny,1);
    end
end

function cache = local_cache_clean_trace(cache, U, case_type, sea_name, omega_abs, trace_clean)
    key = sprintf('U%03.0f_%s', U, char(case_type));
    key = matlab.lang.makeValidName(key);
    if ~isfield(cache, key)
        cache.(key) = struct();
        cache.(key).U = U;
        cache.(key).case_type = case_type;
        cache.(key).omega_abs = omega_abs(:);
        cache.(key).sea_names = strings(0,1);
        cache.(key).traces = [];
    end
    cache.(key).sea_names(end+1,1) = string(sea_name);
    cache.(key).traces(:,end+1) = trace_clean(:);
end

function local_write_clean_overlay_plots(diag_dir, cache)
    keys = fieldnames(cache);
    for ik = 1:numel(keys)
        C = cache.(keys{ik});
        fig = figure('Visible','off','Color','w','Name',keys{ik});
        ax = axes(fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
        for i = 1:size(C.traces,2)
            plot(ax, C.omega_abs, C.traces(:,i), 'LineWidth', 1.4, 'DisplayName', C.sea_names(i));
        end
        xlabel(ax, '\omega_{abs} [rad/s]');
        ylabel(ax, 'Mean response PSD trace');
        title(ax, sprintf('Clean response PSD, U=%.3g, %s', C.U, C.case_type), 'Interpreter','none');
        legend(ax, 'Location','best', 'Interpreter','none');
        out = fullfile(diag_dir, sprintf('FP03_clean_response_overlay_%s.png', keys{ik}));
        local_save_png(fig, out);
        close(fig);
    end
end

function Sb = local_band_clean_psd(T_line, line_power_band)
    % Expected clean cross-spectrum on the lines with the band-averaged truth.
    [Nl, Nb, Ny] = size(T_line);
    Sb = complex(zeros(Ny, Ny, Nl), 0);
    for k = 1:Nl
        for j = find(line_power_band(k, :) > 0)
            t = reshape(T_line(k, j, :), Ny, 1);
            Sb(:,:,k) = Sb(:,:,k) + line_power_band(k, j) * (t * t');
        end
    end
end

function T = local_welch_checks(Wc, est_snap, Nr_list, Syy_true, noise_var, fs, ...
    U, sea_name, case_type, snr_db, icfg)
    % Ratios to the expected values on the Welch lines:
    %   energy_ratio   sum over lines of trace, Welch wave part / band truth
    %   peak_ratio     same, at the peak line of the band truth
    %   tail_ratio     lines below 1 % of the peak (leakage shows as > 1)
    %   noise_ratio    Welch noise part / expected noise covariance
    %   snapshot_energy_ratio  idealised snapshot data, total energy / truth
    Sb = local_band_clean_psd(Wc.T_lines, Wc.line_power_lines);
    tb = local_trace_psd(Sb);
    [~, kp] = max(tb);
    tail = tb < 0.01 * max(tb);
    tn = local_trace_psd(Wc.Ryy_expected_lines);
    n = numel(Wc.est);
    rows = cell(n, 1);
    for i = 1:n
        e = Wc.est(i);
        tw = local_trace_psd(e.Syy_wave_sample);
        tnoise = local_trace_psd(e.Ryy_noise_sample);
        Ns = e.diagnostics.n_segments;
        js = find(Nr_list == Ns, 1);
        snap_ratio = NaN;
        if ~isempty(js)
            snap_ratio = sum(local_trace_psd(est_snap(js).Syy_wave_sample)) / sum(local_trace_psd(Syy_true));
        end
        rows{i} = table(U, string(sea_name), string(case_type), snr_db, icfg, Ns, ...
            e.diagnostics.n_effective_averages, e.diagnostics.record_duration_s / 3600, ...
            numel(Wc.lines), ...
            sum(tw) / sum(tb), tw(kp) / tb(kp), sum(tw(tail)) / max(sum(tb(tail)), realmin), ...
            mean(tnoise) / max(mean(tn), realmin), snap_ratio, ...
            'VariableNames', {'U', 'sea', 'case_type', 'snr_db', 'config', 'n_segments', ...
            'n_effective', 'record_hours', 'n_lines', 'energy_ratio', 'peak_ratio', ...
            'tail_ratio', 'noise_ratio', 'snapshot_energy_ratio'});
    end
    T = vertcat(rows{:});
end

function local_plot_welch_diagnostic(diag_dir, omega_abs, Wc, est_snap, Nr_list, ...
    Syy_true, noise_var, fs, U, sea_name, case_type, snr_db)
    % Four panels on the Welch (encounter-frequency) lines:
    %  1. Mean PSD trace (log): band-averaged truth and Welch estimates;
    %     at U = 0 also the line-centre truth and the snapshot estimate.
    %  2. Welch / band truth per line (bias: peak smoothing, tail leakage).
    %  3. Noise: Welch noise part vs expected.
    %  4. First 120 s of the measured record, sensor 1.
    lines = Wc.lines;
    Sb = local_band_clean_psd(Wc.T_lines, Wc.line_power_lines);
    tb = local_trace_psd(Sb);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1300 850]);

    subplot(2, 2, 1); hold on; grid on; box on;
    if abs(U) < 1e-12
        semilogy(omega_abs, local_trace_psd(Syy_true), 'k-', 'LineWidth', 1.8, 'DisplayName', 'truth at line centres');
    end
    semilogy(lines, tb, 'k:', 'LineWidth', 1.8, 'DisplayName', 'truth, band average');
    if abs(U) < 1e-12
        js = numel(Nr_list);
        semilogy(omega_abs, local_trace_psd(est_snap(js).Syy_wave_sample), '-', 'Color', [0.6 0.6 0.6], ...
            'DisplayName', sprintf('snapshots, N_r = %d', Nr_list(js)));
    end
    for i = 1:numel(Wc.est)
        semilogy(lines, local_trace_psd(Wc.est(i).Syy_wave_sample), 'LineWidth', 1.1, ...
            'DisplayName', sprintf('Welch, %d segments', Wc.est(i).diagnostics.n_segments));
    end
    set(gca, 'YScale', 'log');
    ylim(max(tb) * [1e-6 3]);
    xlabel('\omega_e [rad/s]'); ylabel('mean PSD trace (wave part)');
    legend('Location', 'southwest');
    title('Wave part: truth vs estimates');

    subplot(2, 2, 2); hold on; grid on; box on;
    for i = 1:numel(Wc.est)
        r = local_trace_psd(Wc.est(i).Syy_wave_sample) ./ max(tb, realmin);
        r(tb < 1e-6 * max(tb)) = NaN;
        plot(lines, r, 'LineWidth', 1.0, 'DisplayName', sprintf('%d segments', Wc.est(i).diagnostics.n_segments));
    end
    yline(1, 'k-', 'HandleVisibility', 'off');
    set(gca, 'YScale', 'log'); ylim([0.1 10]);
    xlabel('\omega_e [rad/s]'); ylabel('Welch / band truth');
    legend('Location', 'northwest');
    title('Ratio per line (lines above 1e-6 of the peak)');

    subplot(2, 2, 3); hold on; grid on; box on;
    plot(lines, local_trace_psd(Wc.Ryy_expected_lines), 'k-', 'LineWidth', 1.6, 'DisplayName', 'expected');
    plot(lines, local_trace_psd(Wc.est(end).Ryy_noise_sample), '-', 'DisplayName', ...
        sprintf('Welch, %d segments', Wc.est(end).diagnostics.n_segments));
    xlabel('\omega_e [rad/s]'); ylabel('mean noise trace');
    legend('Location', 'best');
    title(sprintf('Noise part (SNR %g dB)', snr_db));

    subplot(2, 2, 4); hold on; grid on; box on;
    if isfield(Wc.time_series, 'y_measured') && ~isempty(Wc.time_series.y_measured)
        ts = Wc.time_series;
        m = ts.t <= 120;
        if isfield(ts, 'y_noise')
            plot(ts.t(m), ts.y_noise(m, 1), 'Color', [0.85 0.4 0.1], 'DisplayName', 'noise');
            plot(ts.t(m), ts.y_wave(m, 1), 'b-', 'LineWidth', 1.0, 'DisplayName', 'wave');
        end
        plot(ts.t(m), ts.y_measured(m, 1), 'k:', 'LineWidth', 0.8, 'DisplayName', 'measured');
        legend('Location', 'best');
    else
        text(0.1, 0.5, 'time series not stored for this configuration');
    end
    xlabel('t [s]'); ylabel('sensor 1');
    title(sprintf('Record: %.1f h, %d components (%.0f per line), %d lines', ...
        Wc.info.record_duration_s/3600, Wc.info.n_components, Wc.info.components_per_line, ...
        Wc.info.n_lines));

    sgtitle(sprintf('FP03 Welch check: U=%g, %s, %s, SNR %g dB', U, sea_name, case_type, snr_db), ...
        'Interpreter', 'none');
    out = fullfile(diag_dir, sprintf('FP03_welch_check_U%03.0f_%s_%s_%s.png', ...
        U, sea_name, case_type, local_snr_tag(snr_db)));
    local_save_png(fig, out);
    close(fig);
end

function local_plot_noise_diagnostic(diag_dir, omega_abs, Syy_true, Syy_measured, snr_db, U, sea_name, case_type, cfg_name)
    fig = figure('Visible','off','Color','w','Name','noise_diagnostic');
    ax = axes(fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    plot(ax, omega_abs, local_trace_psd(Syy_true), 'LineWidth', 1.6, 'DisplayName', 'clean');
    plot(ax, omega_abs, local_trace_psd(Syy_measured), '--', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('measured %s', local_snr_tag(snr_db)));
    xlabel(ax, '\omega_{abs} [rad/s]');
    ylabel(ax, 'Mean response PSD trace');
    title(ax, sprintf('Noise diagnostic U=%.3g, %s, %s, %s', U, sea_name, case_type, cfg_name), 'Interpreter','none');
    legend(ax, 'Location','best', 'Interpreter','none');
    out = fullfile(diag_dir, sprintf('FP03_noise_example_U%03.0f_%s_%s_%s.png', U, sea_name, case_type, local_snr_tag(snr_db)));
    local_save_png(fig, out);
    close(fig);
end

function local_plot_summary_peak_response(diag_dir, summary)
    if isempty(summary), return; end
    % Use SNR inf and first sensor config where possible.
    snrs = [summary.snr_db];
    idx = isinf(snrs);
    if ~any(idx), idx = true(size(snrs)); end
    S = summary(idx);
    if isempty(S), return; end

    labels = strings(numel(S),1);
    vals = zeros(numel(S),1);
    for i = 1:numel(S)
        labels(i) = sprintf('U%g %s %s', S(i).U, S(i).sea_case, S(i).case_type);
        vals(i) = S(i).peak_response_psd;
    end

    fig = figure('Visible','off','Color','w','Name','peak_response_summary');
    ax = axes(fig);
    bar(ax, categorical(labels), vals);
    grid(ax,'on'); box(ax,'on');
    ylabel(ax, 'Peak mean response PSD trace');
    title(ax, 'FP03 clean response peak summary', 'Interpreter','none');
    xtickangle(ax, 35);
    out = fullfile(diag_dir, 'FP03_peak_response_summary.png');
    local_save_png(fig, out);
    close(fig);
end

function local_plot_noise_summary(diag_dir, summary)
    if isempty(summary), return; end
    % Representative first U/sea/case/config across SNR.
    U0 = summary(1).U;
    sea0 = summary(1).sea_case;
    case0 = summary(1).case_type;
    cfg0 = summary(1).sensor_config;

    keep = false(numel(summary),1);
    for i = 1:numel(summary)
        keep(i) = summary(i).U == U0 && summary(i).sea_case == sea0 && ...
            summary(i).case_type == case0 && summary(i).sensor_config == cfg0;
    end
    S = summary(keep);
    if isempty(S), return; end

    x = strings(numel(S),1);
    y = zeros(numel(S),1);
    for i = 1:numel(S)
        x(i) = local_snr_tag(S(i).snr_db);
        y(i) = S(i).noise_var;
    end

    fig = figure('Visible','off','Color','w','Name','noise_summary');
    ax = axes(fig);
    bar(ax, categorical(x), y);
    grid(ax,'on'); box(ax,'on');
    ylabel(ax, 'Diagonal noise PSD variance');
    title(ax, sprintf('Noise level summary U=%.3g, %s, %s, %s', U0, sea0, case0, cfg0), 'Interpreter','none');
    out = fullfile(diag_dir, 'FP03_noise_variance_summary.png');
    local_save_png(fig, out);
    close(fig);
end

function local_save_png(fig, out)
    try
        exportgraphics(fig, out, 'Resolution', 200);
    catch
        print(fig, out, '-dpng', '-r200');
    end
end
