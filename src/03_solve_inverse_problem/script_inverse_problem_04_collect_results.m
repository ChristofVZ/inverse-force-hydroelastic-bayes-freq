% ==========================================================================
% Pipeline 3 — Step 04
%
% File:
%   script_inverse_problem_04_collect_results.m
%
% Purpose:
%   Collect all completed inverse-problem result files into one validated,
%   manuscript-ready catalog.
%
% Role in the pipeline:
%   This script does not solve inverse problems. It scans the result files
%   produced by Script 03, extracts case metadata, solver performance,
%   physical wave metrics, noise-estimation diagnostics, and computational
%   timings, and stores them in flat MATLAB tables.
%
% Run order:
%   01) script_inverse_problem_01_define_settings.m
%   02) script_inverse_problem_02_define_cases.m
%   03) script_inverse_problem_03_solve_cases.m
%   04) this script
%
% Inputs:
%   data/03_solve_inverse_problem/
%       data_inverse_problem_01_settings_default.mat
%       data_inverse_problem_02_cases_default.mat
%
%   data/03_solve_inverse_problem/results/
%       result_<case-id>.mat
%
% Outputs:
%   data/03_solve_inverse_problem/
%       data_inverse_problem_04_results_catalog_default.mat
%       data_inverse_problem_04_case_catalog_default.csv
%       data_inverse_problem_04_solver_catalog_default.csv
%       data_inverse_problem_04_missing_cases_default.csv
%
% Saved MATLAB variables:
%   case_catalog
%   solver_catalog
%   missing_cases
%   collection_info
%
% Catalog design:
%
%   case_catalog
%       One row per inverse case.
%
%   solver_catalog
%       One row per case x solver x selection mode.
%
%   missing_cases
%       Cases defined by Script 02 for which no completed result file exists.
%
% Selection modes:
%   direct
%       LS estimate.
%
%   oracle
%       Parameter selected using synthetic truth.
%
%   heuristic
%       Practical parameter selection:
%           Tikhonov -> GCV
%           SBE       -> marginal likelihood
%
% Notes:
%   - No legacy spectrum-scaling correction is applied here.
%   - The revised inverse formulation should already return directional
%     spectral density because 2*DeltaOmega*DeltaBeta is included in Acal.
%   - Script 04 records both oracle and heuristic results where available,
%     but manuscript figures should normally emphasize heuristic selection.
% ==========================================================================

%% Housekeeping
clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 04: collect inverse-problem results\n');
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

data_inverse = fullfile(repo_root, 'data', '03_solve_inverse_problem');
fprintf('Project root: %s\n', repo_root);
% REVISION: read the revision results written by Script 03. (The original
% pointed at 'script_inverse_problem_03_solve_cases' while Script 03 wrote
% to 'results'; both now use 'results_revision'.)
results_dir = fullfile(data_inverse, 'results_paper');
addpath(fullfile(repo_root, 'src', '03_solve_inverse_problem', 'solvers'));  % map_encounter_to_absolute
rehash path;   % pick up new files in folders already on the path (REVISION 7)
if exist('map_encounter_to_absolute', 'file') ~= 2
    error(['map_encounter_to_absolute.m not found. It should be in ' ...
           'src/03_solve_inverse_problem/solvers. Extract the full code zip ' ...
           'again (all folders), then run: clear functions; rehash']);
end

if ~isfolder(results_dir)
    error('Missing inverse result directory: %s', results_dir);
end

%% Input and output files

settings_file = fullfile(data_inverse, ...
    'data_inverse_problem_01_settings_default.mat');

cases_file = fullfile(data_inverse, ...
    'data_inverse_problem_02_cases_default.mat');

out_mat = fullfile(data_inverse, ...
    'data_inverse_problem_04_results_catalog_default.mat');

out_case_csv = fullfile(data_inverse, ...
    'data_inverse_problem_04_case_catalog_default.csv');

out_solver_csv = fullfile(data_inverse, ...
    'data_inverse_problem_04_solver_catalog_default.csv');

out_missing_csv = fullfile(data_inverse, ...
    'data_inverse_problem_04_missing_cases_default.csv');

local_assert_file(settings_file);
local_assert_file(cases_file);

S = load(settings_file, 'cfg');
if ~isfield(S, 'cfg')
    error('Missing variable cfg in %s.', settings_file);
end
cfg = S.cfg;

S = load(cases_file, 'cases', 'study_design');
if ~isfield(S, 'cases')
    error('Missing variable cases in %s.', cases_file);
end
cases = S.cases;

if isfield(S, 'study_design')
    study_design = S.study_design;
else
    study_design = struct();
end

%% Collection settings

collect = struct();

collect.include_failed_files = false;
collect.include_oracle_rows = true;
collect.include_heuristic_rows = true;
collect.include_direct_rows = true;

% Solver ordering used in tables and later figures.
collect.solver_order = [ ...
    "ls", ...
    "tik0", ...
    "tik1", ...
    "tik2", ...
    "sbe_rw", ...
    "sbe_ar2" ...
];

%% Discover result files

result_files = dir(fullfile(results_dir, 'result_*.mat'));

if isempty(result_files)
    error('No inverse result files found in %s.', results_dir);
end

% Exclude failed files unless explicitly requested.
is_failed_name = contains(string({result_files.name}), '_FAILED');
if ~collect.include_failed_files
    result_files = result_files(~is_failed_name);
end

% REVISION 8: collect only the cases defined in the current Script 02
% file, so results of older case definitions in the same folder (e.g. the
% multidirectional runs without direction smoothing, other IDs) are not
% mixed into the tables.
expected = "result_" + string({cases.id}) + ".mat";
keep = ismember(string({result_files.name}), expected);
if any(~keep)
    fprintf('Ignoring %d result file(s) not in the current case list.\n', sum(~keep));
end
result_files = result_files(keep);

fprintf('Found %d candidate result files.\n', numel(result_files));

%% Preallocate row collections

case_rows = repmat(local_empty_case_row(), 0, 1);
solver_rows = repmat(local_empty_solver_row(), 0, 1);

loaded_case_ids = strings(0,1);
invalid_files = strings(0,1);
invalid_messages = strings(0,1);

%% Load and flatten every result file

for ifile = 1:numel(result_files)

    result_file = fullfile(result_files(ifile).folder, ...
        result_files(ifile).name);

    fprintf('  [%3d/%3d] %s\n', ...
        ifile, numel(result_files), result_files(ifile).name);

    try
        result = local_load_result(result_file);

        if ~isfield(result, 'status') || ...
                string(result.status) ~= "completed"
            warning('Skipping non-completed result: %s', result_file);
            continue;
        end

        case_row = local_build_case_row(result, result_file);
        case_rows(end+1,1) = case_row; %#ok<SAGROW>
        loaded_case_ids(end+1,1) = string(case_row.CaseID); %#ok<SAGROW>

        solver_names = local_available_solvers(result, collect.solver_order);

        for isolver = 1:numel(solver_names)
            solver_name = solver_names(isolver);

            selection_modes = local_available_selection_modes( ...
                result, solver_name, collect);

            for imode = 1:numel(selection_modes)
                mode = selection_modes(imode);

                row = local_build_solver_row( ...
                    result, result_file, solver_name, mode);

                solver_rows(end+1,1) = row; %#ok<SAGROW>
            end
        end

    catch ME
        invalid_files(end+1,1) = string(result_file); %#ok<SAGROW>
        invalid_messages(end+1,1) = string(ME.message); %#ok<SAGROW>
        warning('Could not collect result file %s:\n%s', ...
            result_file, ME.message);
    end
end

%% Convert to tables

if isempty(case_rows)
    case_catalog = struct2table(local_empty_case_row());
    case_catalog(1,:) = [];
else
    case_catalog = struct2table(case_rows);
end

if isempty(solver_rows)
    solver_catalog = struct2table(local_empty_solver_row());
    solver_catalog(1,:) = [];
else
    solver_catalog = struct2table(solver_rows);
end

%% Remove accidental duplicate rows

if ~isempty(case_catalog)
    [~, ia] = unique(case_catalog.CaseID, 'stable');
    if numel(ia) < height(case_catalog)
        warning('Duplicate case rows found. Keeping the first occurrence.');
        case_catalog = case_catalog(sort(ia),:);
    end
end

if ~isempty(solver_catalog)
    solver_key = ...
        solver_catalog.CaseID + "|" + ...
        solver_catalog.Solver + "|" + ...
        solver_catalog.SelectionMode;

    [~, ia] = unique(solver_key, 'stable');
    if numel(ia) < height(solver_catalog)
        warning('Duplicate solver rows found. Keeping the first occurrence.');
        solver_catalog = solver_catalog(sort(ia),:);
    end
end

%% Study tags from the current case list (REVISION 17)
% A result file keeps the tags its case had when it was solved. When Script
% 02 later merges a new study into an existing case (same settings), only
% the case list knows the new tag, so the tags are taken from there.
case_ids = string(arrayfun(@(c) string(c.id), cases, 'UniformOutput', false));
case_tags = string(arrayfun(@(c) strjoin(string(c.study.tags), ';'), cases, 'UniformOutput', false));
for nm = ["case_catalog", "solver_catalog"]
    T = eval(nm);
    if isempty(T) || ~ismember('StudyTags', T.Properties.VariableNames), continue; end
    [found, loc] = ismember(string(T.CaseID), case_ids);
    T.StudyTags(found) = case_tags(loc(found));
    if nm == "case_catalog", case_catalog = T; else, solver_catalog = T; end
end

%% Sort catalogs

if ~isempty(case_catalog)
    case_catalog = sortrows(case_catalog, ...
        {'SeaType', 'Tp', 'U', 'Nm', 'Nbeta', 'CaseID'});
end

if ~isempty(solver_catalog)
    solver_catalog.SolverOrder = local_solver_order_index( ...
        solver_catalog.Solver, collect.solver_order);

    solver_catalog.SelectionOrder = ...
        local_selection_order_index(solver_catalog.SelectionMode);

    solver_catalog = sortrows(solver_catalog, ...
        {'SeaType', 'Tp', 'U', 'Nm', 'Nbeta', ...
         'SolverOrder', 'SelectionOrder', 'CaseID'});

    solver_catalog.SolverOrder = [];
    solver_catalog.SelectionOrder = [];
end

%% Identify missing cases

expected_case_ids = string({cases.id}).';
missing_mask = ~ismember(expected_case_ids, loaded_case_ids);
missing_case_structs = cases(missing_mask);

if isempty(missing_case_structs)
    missing_cases = table( ...
        strings(0,1), strings(0,1), zeros(0,1), zeros(0,1), ...
        strings(0,1), zeros(0,1), strings(0,1), ...
        'VariableNames', { ...
            'CaseID', 'Description', 'Tp', 'U', ...
            'SeaType', 'SNRdB', 'NoiseTreatment'});
else
    nmissing = numel(missing_case_structs);

    CaseID = strings(nmissing,1);
    Description = strings(nmissing,1);
    Tp = nan(nmissing,1);
    U = nan(nmissing,1);
    SeaType = strings(nmissing,1);
    SNRdB = nan(nmissing,1);
    NoiseTreatment = strings(nmissing,1);

    for i = 1:nmissing
        c = missing_case_structs(i);

        CaseID(i) = string(c.id);
        Description(i) = string(c.description);
        Tp(i) = double(c.input.Tp);
        U(i) = double(c.input.U);
        SeaType(i) = string(c.input.sea_type);
        SNRdB(i) = double(c.input.snr_db);

        if isfield(c.inverse, 'noise_treatment')
            NoiseTreatment(i) = string(c.inverse.noise_treatment);
        else
            NoiseTreatment(i) = "";
        end
    end

    missing_cases = table( ...
        CaseID, Description, Tp, U, SeaType, SNRdB, NoiseTreatment);
end

%% Validation summary

collection_info = struct();

collection_info.created_utc = ...
    datestr(datetime('now', 'TimeZone', 'UTC'), ...
    'yyyy-mm-ddTHH:MM:SSZ');

collection_info.repo_root = repo_root;
collection_info.settings_file = settings_file;
collection_info.cases_file = cases_file;
collection_info.results_dir = results_dir;

collection_info.n_defined_cases = numel(cases);
collection_info.n_completed_cases = height(case_catalog);
collection_info.n_missing_cases = height(missing_cases);
collection_info.n_solver_rows = height(solver_catalog);
collection_info.n_invalid_files = numel(invalid_files);

collection_info.invalid_files = invalid_files;
collection_info.invalid_messages = invalid_messages;

collection_info.solver_order = collect.solver_order;
collection_info.selection_modes = ...
    ["direct", "discrepancy", "heuristic", "oracle"];

collection_info.notes = [ ...
    "No legacy spectrum scaling correction was applied. ", ...
    "All physical metrics were computed directly from the directional ", ...
    "spectral density stored in the revised inverse result files." ...
];

%% Print concise summary

fprintf('\n============================================================\n');
fprintf('COLLECTION SUMMARY\n');
fprintf('============================================================\n');
fprintf('Defined cases     : %d\n', collection_info.n_defined_cases);
fprintf('Completed cases   : %d\n', collection_info.n_completed_cases);
fprintf('Missing cases     : %d\n', collection_info.n_missing_cases);
fprintf('Solver rows       : %d\n', collection_info.n_solver_rows);
fprintf('Invalid files     : %d\n', collection_info.n_invalid_files);

if ~isempty(solver_catalog)
    fprintf('\nRows by solver and selection mode:\n');

    [group_id, solver_group, selection_group] = findgroups( ...
        solver_catalog.Solver, ...
        solver_catalog.SelectionMode);

    group_count = splitapply(@numel, ...
        solver_catalog.CaseID, ...
        group_id);

    summary_counts = table( ...
        solver_group, ...
        selection_group, ...
        group_count, ...
        'VariableNames', { ...
            'Solver', ...
            'SelectionMode', ...
            'GroupCount'});

    disp(summary_counts);
end

%% Save MAT and CSV outputs

save(out_mat, ...
    'case_catalog', ...
    'solver_catalog', ...
    'missing_cases', ...
    'collection_info', ...
    'study_design', ...
    '-v7.3');

writetable(case_catalog, out_case_csv);
writetable(solver_catalog, out_solver_csv);
writetable(missing_cases, out_missing_csv);

fprintf('\nWrote:\n');
fprintf('  %s\n', out_mat);
fprintf('  %s\n', out_case_csv);
fprintf('  %s\n', out_solver_csv);
fprintf('  %s\n', out_missing_csv);

%% Local helpers

function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function result = local_load_result(result_file)
    S = load(result_file);

    if isfield(S, 'result')
        result = S.result;
    elseif isfield(S, 'results')
        result = S.results;
    else
        error('File does not contain variable result or results.');
    end
end

function row = local_empty_case_row()
    row = struct();

    row.CaseID = "";
    row.BaseID = "";               % REVISION 12: case ID without the record suffix
    row.Description = "";
    row.StudyTags = "";

    row.Tp = NaN;
    row.U = NaN;
    row.SeaType = "";
    row.SNRdB = NaN;
    row.NAverages = NaN;
    row.SensorConfigIndex = NaN;
    row.NoiseTreatment = "";

    row.Nm = NaN;
    row.Nbeta = NaN;
    row.Nomega = NaN;
    row.Ny = NaN;

    row.ConditionMedian = NaN;
    row.RankMean = NaN;

    row.NoiseRelErrorExpected = NaN;
    row.NoiseRelErrorSample = NaN;
    row.NoiseTimeVarianceTrue = NaN;
    row.NoiseTimeVarianceEstimated = NaN;

    row.TotalCaseTime = NaN;
    row.ResultFile = "";
end

function row = local_empty_solver_row()
    row = struct();

    row.CaseID = "";
    row.BaseID = "";               % REVISION 12: case ID without the record suffix
    row.Description = "";
    row.StudyTags = "";

    row.Tp = NaN;
    row.U = NaN;
    row.SeaType = "";
    row.SNRdB = NaN;
    row.NAverages = NaN;
    row.SensorConfigIndex = NaN;
    row.NoiseTreatment = "";

    row.Nm = NaN;
    row.Nbeta = NaN;
    row.Nomega = NaN;
    row.Ny = NaN;

    row.Solver = "";
    row.SolverLabel = "";
    row.SelectionMode = "";

    row.SpectrumRelError = NaN;    % REVISION 7: absolute frequency domain
    row.SpectrumRelErrorRaw = NaN;
    row.SpectrumRelErrorEnc = NaN; % encounter domain (what the inverse solves)
    row.DataModel = "";
    row.Realization = 0;
    row.MuBeta = 0;                % REVISION 8: direction smoothing weight
    row.EquivTik1 = NaN;           % REVISION 12: max rel. diff Tik-1 vs SBE AR(1)
    row.EquivTik2 = NaN;           %              Tik-2 vs SBE AR(2)
    row.NegativeBinFraction = NaN;
    row.NegativeEnergyRatio = NaN;
    row.SelectedOnGridEdge = false;
    row.Rho = NaN;                 % prior decay factor of Tik-1/2 and SBE
    row.DiscrepancyReached = NaN;  % discrepancy rows: 1 if the target was reachable
    row.PosteriorSigma2 = NaN;     % SBE, discrepancy rows only
    row.Coverage2sd = NaN;         % SBE, discrepancy rows only
    row.Coverage2sdMC = NaN;       % REVISION 18: noise-study rows, Monte Carlo bounds
    row.Weighting = "";            % REVISION 18: noise-study rows: equal / sampling
    row.Rule = "";                 % REVISION 18: noise-study rows: the rule for q
    row.SolveTimeIQR = NaN;
    row.NumEvaluations = NaN;
    row.TikImplementation = "";

    row.HsTrue = NaN;
    row.HsEstimate = NaN;
    row.HsRelError = NaN;

    row.OmegaPeakTrue = NaN;
    row.OmegaPeakEstimate = NaN;
    row.OmegaPeakError = NaN;

    row.BetaMeanTrueDeg = NaN;
    row.BetaMeanEstimateDeg = NaN;
    row.BetaMeanErrorDeg = NaN;

    row.DirectionalRTrue = NaN;
    row.DirectionalREstimate = NaN;
    row.DirectionalRError = NaN;

    row.SelectedLambda = NaN;
    row.SelectedQ = NaN;

    row.SolveTime = NaN;
    row.SweepTime = NaN;
    row.TotalSolverTime = NaN;

    row.ConditionMedian = NaN;
    row.RankMean = NaN;

    row.ResultFile = "";
end

function row = local_build_case_row(result, result_file)
    row = local_empty_case_row();

    row.CaseID = string(result.case.id);
    row.BaseID = regexprep(row.CaseID, '_r\d+$', '');
    row.Description = string(result.case.description);

    if isfield(result.case, 'study') && ...
            isfield(result.case.study, 'tags')
        row.StudyTags = strjoin( ...
            string(result.case.study.tags), ';');
    end

    row.Tp = double(result.case.input.Tp);
    row.U = double(result.case.input.U);
    row.SeaType = string(result.case.input.sea_type);
    row.SNRdB = double(result.case.input.snr_db);
    if isfield(result.case.input, 'n_averages')
        row.NAverages = double(result.case.input.n_averages);
    else
        row.NAverages = 100;   % results from before the averaging study
    end
    row.SensorConfigIndex = ...
        double(result.case.input.sensor_config_index);

    if isfield(result.input, 'noise_treatment')
        row.NoiseTreatment = string(result.input.noise_treatment);
    elseif isfield(result.case.inverse, 'noise_treatment')
        row.NoiseTreatment = ...
            string(result.case.inverse.noise_treatment);
    end

    row.Nm = double(result.dimensions.Nm_inverse);
    row.Nbeta = double(result.dimensions.Nbeta);
    row.Nomega = double(result.dimensions.K);
    row.Ny = double(result.dimensions.Ny);

    if isfield(result.metrics, 'condition_median')
        row.ConditionMedian = ...
            double(result.metrics.condition_median);
    elseif isfield(result.inverse, 'system_info') && ...
            isfield(result.inverse.system_info, 'median_condition')
        row.ConditionMedian = ...
            double(result.inverse.system_info.median_condition);
    end

    if isfield(result.metrics, 'rank_mean')
        row.RankMean = double(result.metrics.rank_mean);
    elseif isfield(result.inverse, 'system_info') && ...
            isfield(result.inverse.system_info, 'mean_rank')
        row.RankMean = ...
            double(result.inverse.system_info.mean_rank);
    end

    if isfield(result.input, 'noise_info')
        n = result.input.noise_info;

        if isfield(n, 'relative_error_vs_expected')
            row.NoiseRelErrorExpected = ...
                double(n.relative_error_vs_expected);
        end

        if isfield(n, 'relative_error_vs_sample')
            row.NoiseRelErrorSample = ...
                double(n.relative_error_vs_sample);
        end

        if isfield(n, 'true_equal_channel_time_variance')
            row.NoiseTimeVarianceTrue = ...
                double(n.true_equal_channel_time_variance);
        end

        if isfield(n, 'estimated_mean_time_variance')
            row.NoiseTimeVarianceEstimated = ...
                double(n.estimated_mean_time_variance);
        end
    end

    if isfield(result, 'timing') && ...
            isfield(result.timing, 'total')
        row.TotalCaseTime = double(result.timing.total);
    end

    row.ResultFile = string(result_file);
end

function solver_names = local_available_solvers(result, preferred_order)
    available = string(fieldnames(result.solvers));

    solver_names = preferred_order(ismember(preferred_order, available));

    extras = setdiff(available, preferred_order, 'stable');
    solver_names = [solver_names(:); extras(:)];
end

function modes = local_available_selection_modes(result, solver_name, collect)
    solver_name = lower(string(solver_name));

    switch solver_name
        case "ls"
            if collect.include_direct_rows
                modes = "direct";
            else
                modes = strings(0,1);
            end

        case {"tik0", "tik1", "tik2"}
            modes = strings(0,1);

            % REVISION 3: discrepancy principle = primary data-driven rule.
            if isfield(result.solvers.(solver_name), 'discrepancy')
                modes(end+1,1) = "discrepancy";
            end

            if collect.include_heuristic_rows && ...
                    isfield(result.solvers.(solver_name), 'gcv')
                modes(end+1,1) = "heuristic"; %#ok<AGROW>
            end

            if collect.include_oracle_rows && ...
                    isfield(result.solvers.(solver_name), 'oracle')
                modes(end+1,1) = "oracle"; %#ok<AGROW>
            end

        case {"sbe_rw", "sbe_ar2"}
            modes = strings(0,1);

            if isfield(result.solvers.(solver_name), 'discrepancy')
                modes(end+1,1) = "discrepancy";
            end

            if collect.include_heuristic_rows && ...
                    isfield(result.solvers.(solver_name), 'ml')
                modes(end+1,1) = "heuristic"; %#ok<AGROW>
            end

            if collect.include_oracle_rows && ...
                    isfield(result.solvers.(solver_name), 'oracle')
                modes(end+1,1) = "oracle"; %#ok<AGROW>
            end

            % REVISION 18: noise model x rule study (Script 03), sbe_rw only:
            % disc_/ml_/best_ x equal/sampling, adapt_cm, adapt_ml
            if isfield(result.solvers.(solver_name), 'noise_study')
                modes = [modes; string(fieldnames( ...
                    result.solvers.(solver_name).noise_study))]; %#ok<AGROW>
            end

        otherwise
            modes = strings(0,1);
    end
end

function row = local_build_solver_row( ...
    result, result_file, solver_name, selection_mode)

    row = local_empty_solver_row();

    row.CaseID = string(result.case.id);
    row.BaseID = regexprep(row.CaseID, '_r\d+$', '');
    row.Description = string(result.case.description);

    if isfield(result.case, 'study') && ...
            isfield(result.case.study, 'tags')
        row.StudyTags = strjoin( ...
            string(result.case.study.tags), ';');
    end

    row.Tp = double(result.case.input.Tp);
    row.U = double(result.case.input.U);
    row.SeaType = string(result.case.input.sea_type);
    row.SNRdB = double(result.case.input.snr_db);
    if isfield(result.case.input, 'n_averages')
        row.NAverages = double(result.case.input.n_averages);
    else
        row.NAverages = 100;   % results from before the averaging study
    end
    row.SensorConfigIndex = ...
        double(result.case.input.sensor_config_index);

    if isfield(result.input, 'noise_treatment')
        row.NoiseTreatment = string(result.input.noise_treatment);
    elseif isfield(result.case.inverse, 'noise_treatment')
        row.NoiseTreatment = ...
            string(result.case.inverse.noise_treatment);
    end

    row.Nm = double(result.dimensions.Nm_inverse);
    row.Nbeta = double(result.dimensions.Nbeta);
    row.Nomega = double(result.dimensions.K);
    row.Ny = double(result.dimensions.Ny);

    row.Solver = string(solver_name);
    row.SolverLabel = local_solver_display_name(solver_name);
    row.SelectionMode = string(selection_mode);

    Sout = result.solvers.(solver_name);
    [Shat, Shat_raw] = local_get_selected_spectrum( ...
        Sout, solver_name, selection_mode);

    Strue = double(result.truth.sdir_on_inverse_grid);
    omega = double(result.inverse.omega_abs(:));
    beta_rad = double(result.inverse.beta_rad(:));

    if isfield(result.case.input, 'data_model')
        row.DataModel = string(result.case.input.data_model);
    end
    if isfield(result.case.input, 'realization')
        row.Realization = double(result.case.input.realization);
    end
    if isfield(result.case.solver, 'mu_beta')
        row.MuBeta = double(result.case.solver.mu_beta);
    end
    if isfield(result, 'equivalence')
        row.EquivTik1 = result.equivalence.tik1_sbe_rw;
        row.EquivTik2 = result.equivalence.tik2_sbe_ar2;
    end

    % Encounter domain (the domain of the unknowns; equal to the absolute
    % domain at U = 0 and for data on the absolute grid).
    row.SpectrumRelErrorEnc = ...
        norm(Shat - Strue, 'fro') / max(norm(Strue, 'fro'), eps);

    % REVISION 7: map to the absolute domain S(omega, beta). All errors and
    % bulk metrics below are then absolute-domain values.
    if isfield(result, 'absolute') && isfield(result.absolute, 'Strue')
        A = result.absolute;
        Shat = map_encounter_to_absolute(Shat, A.lines, A.a, A.omega);
        Shat_raw = map_encounter_to_absolute(Shat_raw, A.lines, A.a, A.omega);
        Strue = double(A.Strue);
        omega = double(A.omega(:));
    end

    row.SpectrumRelError = ...
        norm(Shat - Strue, 'fro') / max(norm(Strue, 'fro'), eps);

    % REVISION: raw (unconstrained) error and negativity statistics. Shat
    % above is the common projection max(S,0) used for all methods.
    row.SpectrumRelErrorRaw = ...
        norm(Shat_raw - Strue, 'fro') / max(norm(Strue, 'fro'), eps);
    row.NegativeBinFraction = mean(Shat_raw(:) < 0);
    row.NegativeEnergyRatio = sum(abs(min(Shat_raw(:), 0))) / ...
        max(sum(abs(Shat_raw(:))), eps);
    row.SelectedOnGridEdge = local_selected_on_edge(Sout, selection_mode);
    if isfield(result.case, 'solver') && isfield(result.case.solver, 'sbe_rw_a')
        row.Rho = double(result.case.solver.sbe_rw_a);
    end
    if lower(string(selection_mode)) == "discrepancy" && isfield(Sout, 'discrepancy')
        row.DiscrepancyReached = double(Sout.discrepancy.reached);
    end
    if lower(string(selection_mode)) == "discrepancy" && ...
            isfield(Sout, 'discrepancy') && isfield(Sout.discrepancy, 'uncertainty')
        row.PosteriorSigma2 = Sout.discrepancy.uncertainty.sigma2;
        row.Coverage2sd = Sout.discrepancy.uncertainty.coverage_2sd;
    end
    if isfield(Sout, 'noise_study') && isfield(Sout.noise_study, char(selection_mode))
        e = Sout.noise_study.(char(selection_mode));   % REVISION 18
        row.DiscrepancyReached = double(e.reached);
        row.PosteriorSigma2 = double(e.sigma2);
        row.Coverage2sd = double(e.coverage);
        row.Coverage2sdMC = double(e.coverage_mc);
        row.Weighting = string(e.weighting);
        row.Rule = string(e.rule);
        % REVISION 20: the adaptive estimates carry no bounds from Script 03;
        % compute them here from the stored q_k (one filter/smoother run)
        if startsWith(string(selection_mode), "adapt") && ~isfinite(row.Coverage2sd)
            try
                U = adaptive_posterior(result, solver_name, selection_mode);
                row.Coverage2sd = U.coverage_2sd;
                row.PosteriorSigma2 = U.sigma2;
            catch ME
                warning('Bounds of %s/%s: %s', solver_name, selection_mode, ME.message);
            end
        end
    end

    if isfield(result.timing, 'solvers') && ...
            isfield(result.timing.solvers, solver_name)
        tsol = result.timing.solvers.(solver_name);
        if isstruct(tsol) && isfield(tsol, 'selected_solve')
            row.SolveTimeIQR = double(tsol.selected_solve.iqr);
        end
        if isstruct(tsol) && isfield(tsol, 'n_eval')
            row.NumEvaluations = double(tsol.n_eval);
        end
        if isstruct(tsol) && isfield(tsol, 'implementation')
            row.TikImplementation = string(tsol.implementation);
        end
    end

    truth_metrics = local_compute_bulk_metrics( ...
        Strue, omega, beta_rad);

    estimate_metrics = local_compute_bulk_metrics( ...
        Shat, omega, beta_rad);

    row.HsTrue = truth_metrics.Hs;
    row.HsEstimate = estimate_metrics.Hs;
    row.HsRelError = ...
        abs(row.HsEstimate - row.HsTrue) / max(abs(row.HsTrue), eps);

    row.OmegaPeakTrue = truth_metrics.OmegaPeak;
    row.OmegaPeakEstimate = estimate_metrics.OmegaPeak;
    row.OmegaPeakError = ...
        row.OmegaPeakEstimate - row.OmegaPeakTrue;

    row.BetaMeanTrueDeg = truth_metrics.BetaMeanDeg;
    row.BetaMeanEstimateDeg = estimate_metrics.BetaMeanDeg;
    row.BetaMeanErrorDeg = local_wrapped_angle_difference_deg( ...
        row.BetaMeanEstimateDeg, row.BetaMeanTrueDeg);

    row.DirectionalRTrue = truth_metrics.DirectionalR;
    row.DirectionalREstimate = estimate_metrics.DirectionalR;
    row.DirectionalRError = ...
        row.DirectionalREstimate - row.DirectionalRTrue;

    [row.SelectedLambda, row.SelectedQ] = ...
        local_selected_regularization_parameter( ...
            Sout, solver_name, selection_mode);

    [row.SolveTime, row.SweepTime] = ...
        local_solver_timing(result, solver_name);

    row.TotalSolverTime = row.SolveTime;

    if isfinite(row.SweepTime)
        row.TotalSolverTime = ...
            row.TotalSolverTime + row.SweepTime;
    end

    if isfield(result.metrics, 'condition_median')
        row.ConditionMedian = ...
            double(result.metrics.condition_median);
    elseif isfield(result.inverse, 'system_info') && ...
            isfield(result.inverse.system_info, 'median_condition')
        row.ConditionMedian = ...
            double(result.inverse.system_info.median_condition);
    end

    if isfield(result.metrics, 'rank_mean')
        row.RankMean = double(result.metrics.rank_mean);
    elseif isfield(result.inverse, 'system_info') && ...
            isfield(result.inverse.system_info, 'mean_rank')
        row.RankMean = ...
            double(result.inverse.system_info.mean_rank);
    end

    row.ResultFile = string(result_file);
end

function tf = local_selected_on_edge(Sout, selection_mode)
    % REVISION: flag selections that sit on the edge of the search grid.
    tf = false;
    switch lower(string(selection_mode))
        case "heuristic"
            if isfield(Sout, 'gcv') && isfield(Sout.gcv, 'on_grid_edge')
                tf = logical(Sout.gcv.on_grid_edge);
            elseif isfield(Sout, 'ml') && isfield(Sout.ml, 'on_grid_edge')
                tf = logical(Sout.ml.on_grid_edge);
            end
        case "oracle"
            if isfield(Sout, 'oracle') && isfield(Sout.oracle, 'on_grid_edge')
                tf = logical(Sout.oracle.on_grid_edge);
            end
        case "discrepancy"
            if isfield(Sout, 'discrepancy') && isfield(Sout.discrepancy, 'on_grid_edge')
                tf = logical(Sout.discrepancy.on_grid_edge);
            end
        otherwise
            if isfield(Sout, 'noise_study') && isfield(Sout.noise_study, char(selection_mode))
                tf = logical(Sout.noise_study.(char(selection_mode)).on_grid_edge);
            end
    end
end

function [Shat, Shat_raw] = local_get_selected_spectrum( ...
    Sout, solver_name, selection_mode)

    solver_name = lower(string(solver_name));
    selection_mode = lower(string(selection_mode));

    switch selection_mode
        case "direct"
            if ~isfield(Sout, 'shat')
                error('Direct estimate missing for solver %s.', solver_name);
            end
            Shat = Sout.shat;

        case "heuristic"
            if any(solver_name == ["tik0", "tik1", "tik2"])
                if ~isfield(Sout, 'gcv') || ...
                        ~isfield(Sout.gcv, 'shat')
                    error('GCV estimate missing for solver %s.', solver_name);
                end
                Shat = Sout.gcv.shat;

            elseif any(solver_name == ["sbe_rw", "sbe_ar2"])
                if ~isfield(Sout, 'ml') || ...
                        ~isfield(Sout.ml, 'shat')
                    error('ML estimate missing for solver %s.', solver_name);
                end
                Shat = Sout.ml.shat;

            else
                error('Heuristic selection unsupported for %s.', solver_name);
            end

        case "discrepancy"
            if ~isfield(Sout, 'discrepancy') || ~isfield(Sout.discrepancy, 'shat')
                error('Discrepancy estimate missing for solver %s.', solver_name);
            end
            Shat = Sout.discrepancy.shat;

        case "oracle"
            if ~isfield(Sout, 'oracle') || ...
                    ~isfield(Sout.oracle, 'shat')
                error('Oracle estimate missing for solver %s.', solver_name);
            end
            Shat = Sout.oracle.shat;

        otherwise
            if isfield(Sout, 'noise_study') && isfield(Sout.noise_study, char(selection_mode))
                Shat = Sout.noise_study.(char(selection_mode)).shat;   % REVISION 18
            else
                error('Unknown selection mode: %s', selection_mode);
            end
    end

    Shat_raw = double(Shat);
    Shat = max(Shat_raw, 0);
end

function metrics = local_compute_bulk_metrics(S, omega, beta_rad)
    omega = double(omega(:));
    beta_rad = double(beta_rad(:));

    if size(S,1) ~= numel(omega)
        error('Spectrum row dimension does not match omega.');
    end

    if size(S,2) ~= numel(beta_rad)
        error('Spectrum column dimension does not match beta.');
    end

    domega = local_grid_spacing(omega);
    dbeta = local_grid_spacing(beta_rad);

    S = max(double(S), 0);

    S_omega = sum(S .* dbeta.', 2);

    m0 = sum(S_omega .* domega);
    Hs = 4 * sqrt(max(m0, 0));

    [~, ip] = max(S_omega);
    OmegaPeak = omega(ip);

    if numel(beta_rad) == 1
        BetaMeanDeg = mod(rad2deg(beta_rad(1)), 360);
        DirectionalR = 1;
    else
        E_beta = sum(S .* domega, 1);

        a = sum(E_beta(:) .* cos(beta_rad) .* dbeta);
        b = sum(E_beta(:) .* sin(beta_rad) .* dbeta);
        E = sum(E_beta(:) .* dbeta);

        BetaMeanDeg = mod(rad2deg(atan2(b,a)), 360);
        DirectionalR = sqrt(a^2 + b^2) / max(E, eps);
    end

    metrics = struct();
    metrics.m0 = m0;
    metrics.Hs = Hs;
    metrics.OmegaPeak = OmegaPeak;
    metrics.BetaMeanDeg = BetaMeanDeg;
    metrics.DirectionalR = DirectionalR;
end

function [lambda, q] = local_selected_regularization_parameter( ...
    Sout, solver_name, selection_mode)

    lambda = NaN;
    q = NaN;

    solver_name = lower(string(solver_name));
    selection_mode = lower(string(selection_mode));

    if any(solver_name == ["tik0", "tik1", "tik2"])
        switch selection_mode
            case "discrepancy"
                if isfield(Sout, 'discrepancy')
                    lambda = double(Sout.discrepancy.lambda);
                end
            case "heuristic"
                if isfield(Sout, 'gcv') && ...
                        isfield(Sout.gcv, 'lambda')
                    lambda = double(Sout.gcv.lambda);
                end

            case "oracle"
                if isfield(Sout, 'oracle') && ...
                        isfield(Sout.oracle, 'lambda')
                    lambda = double(Sout.oracle.lambda);
                end
        end

    elseif any(solver_name == ["sbe_rw", "sbe_ar2"])
        switch selection_mode
            case "discrepancy"
                if isfield(Sout, 'discrepancy') && isfield(Sout.discrepancy, 'q')
                    q = double(Sout.discrepancy.q);
                end
            case "heuristic"
                if isfield(Sout, 'ml') && isfield(Sout.ml, 'q')
                    q = double(Sout.ml.q);
                end

            case "oracle"
                if isfield(Sout, 'oracle') && ...
                        isfield(Sout.oracle, 'q')
                    q = double(Sout.oracle.q);
                end
            otherwise
                % REVISION 18: noise study (adaptive: median of q_k)
                if isfield(Sout, 'noise_study') && isfield(Sout.noise_study, char(selection_mode))
                    q = double(Sout.noise_study.(char(selection_mode)).q);
                end
        end
    end
end

function [solve_time, sweep_time] = ...
    local_solver_timing(result, solver_name)

    solve_time = NaN;
    sweep_time = NaN;

    solver_name = char(solver_name);

    if ~isfield(result, 'timing') || ...
            ~isfield(result.timing, 'solvers') || ...
            ~isfield(result.timing.solvers, solver_name)
        return;
    end

    timing = result.timing.solvers.(solver_name);

    if isnumeric(timing) && isscalar(timing)
        solve_time = double(timing);
        return;
    end

    if isstruct(timing)
        if isfield(timing, 'single_total')
            solve_time = double(timing.single_total);
        elseif isfield(timing, 'solve_total')
            solve_time = double(timing.solve_total);
        elseif isfield(timing, 'total')
            solve_time = double(timing.total);
        end

        if isfield(timing, 'sweep_total')
            sweep_time = double(timing.sweep_total);
        end
    end
end

function label = local_solver_display_name(solver_name)
    switch lower(string(solver_name))
        case "ls"
            label = "LS";
        case "tik0"
            label = "Tik-0";
        case "tik1"
            label = "Tik-1";
        case "tik2"
            label = "Tik-2";
        case "sbe_rw"
            label = "SBE AR(1)";
        case "sbe_ar2"
            label = "SBE AR(2)";
        otherwise
            label = string(solver_name);
    end
end

function order = local_solver_order_index(names, preferred)
    names = string(names);
    order = nan(size(names));

    for i = 1:numel(names)
        idx = find(preferred == names(i), 1, 'first');
        if isempty(idx)
            order(i) = numel(preferred) + i;
        else
            order(i) = idx;
        end
    end
end

function order = local_selection_order_index(modes)
    modes = string(modes);
    order = nan(size(modes));

    for i = 1:numel(modes)
        switch lower(modes(i))
            case "direct"
                order(i) = 1;
            case "discrepancy"
                order(i) = 2;
            case "heuristic"
                order(i) = 3;
            case "oracle"
                order(i) = 4;
            case {"disc_equal", "disc_sampling", "ml_equal", "ml_sampling", ...
                  "best_equal", "best_sampling", "adapt_cm", "adapt_ml", "adapt_cm_prof"}
                order(i) = 4 + find(lower(modes(i)) == ["disc_equal", "disc_sampling", ...
                    "ml_equal", "ml_sampling", "best_equal", "best_sampling", ...
                    "adapt_cm", "adapt_ml", "adapt_cm_prof"]);
            otherwise
                order(i) = 99;
        end
    end
end

function d = local_wrapped_angle_difference_deg(a, b)
    d = mod((a - b) + 180, 360) - 180;
end

function dx = local_grid_spacing(x)
    x = double(x(:));
    n = numel(x);

    if n == 1
        dx = 1;
        return;
    end

    if any(diff(x) <= 0)
        error('Grid must be strictly increasing.');
    end

    edges = zeros(n+1,1);
    edges(2:n) = 0.5 * (x(1:end-1) + x(2:end));
    edges(1) = x(1) - 0.5 * (x(2) - x(1));
    edges(end) = x(end) + 0.5 * (x(end) - x(end-1));

    dx = diff(edges);
end
