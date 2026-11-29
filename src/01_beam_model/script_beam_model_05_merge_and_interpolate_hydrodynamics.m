% ========================================================================
% Merge the existing and low-frequency Capytaine radiation coefficients,
% then interpolate them onto the intended final power-law frequency grid.
%
% Input files, in data/01_beam_model:
%   data_beam_model_05_hydrodynamic_coefficients.mat
%   data_beam_model_05_hydrodynamic_coefficients_low_frequency.mat
%
% Output:
%   data_beam_model_05_hydrodynamic_coefficients_powerlaw.mat
%
% The output contains the same principal fields used by Script 05:
%   hydrodynamic_coefficients.omega
%   hydrodynamic_coefficients.added_mass
%   hydrodynamic_coefficients.radiation_damping
% ========================================================================

clearvars; close all; clc;

%% User settings
omega_min_final = 1e-3;  % [rad/s]
n_final         = 240;    % number of frequencies in the final grid
power_exponent  = 2.0;   % >1 gives denser spacing at low frequency
make_plots      = true;

old_filename = 'data_beam_model_05_hydrodynamic_coefficients.mat';
new_filename = 'data_beam_model_05_hydrodynamic_coefficients_low_frequency.mat';
out_filename = 'data_beam_model_05_hydrodynamic_coefficients_powerlaw.mat';

%% Find repository root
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
while ~isfile(fullfile(repo_root, '.project-root.txt'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find .project-root.txt above %s.', start_dir);
    end
    repo_root = parent;
end

data_beam = fullfile(repo_root, 'data', '01_beam_model');
old_file = fullfile(data_beam, old_filename);
new_file = fullfile(data_beam, new_filename);
out_file = fullfile(data_beam, out_filename);

assert(isfile(old_file), 'Missing old hydro file: %s', old_file);
assert(isfile(new_file), 'Missing low-frequency hydro file: %s', new_file);

%% Load old and new results
S_old = load(old_file, 'hydrodynamic_coefficients');
S_new = load(new_file, 'hydrodynamic_coefficients');

H_old = S_old.hydrodynamic_coefficients;
H_new = S_new.hydrodynamic_coefficients;

omega_old = H_old.omega(:);
omega_new = H_new.omega(:);

A_old = local_frequency_first(H_old.added_mass, numel(omega_old));
B_old = local_frequency_first(H_old.radiation_damping, numel(omega_old));
A_new = local_frequency_first(H_new.added_mass, numel(omega_new));
B_new = local_frequency_first(H_new.radiation_damping, numel(omega_new));

assert(size(A_old,2) == size(A_new,2) && size(A_old,3) == size(A_new,3), ...
    'Old and new added-mass matrices have incompatible dimensions.');
assert(isequal(size(A_old), size(B_old)), 'Old A/B dimensions differ.');
assert(isequal(size(A_new), size(B_new)), 'New A/B dimensions differ.');

% Sort each source independently.
[omega_old, idx] = sort(omega_old);
A_old = A_old(idx,:,:);
B_old = B_old(idx,:,:);

[omega_new, idx] = sort(omega_new);
A_new = A_new(idx,:,:);
B_new = B_new(idx,:,:);

%% Merge raw calculated values
% Keep only genuinely lower frequencies from the new calculation. At and
% above the original cutoff, retain the original production values.
old_cutoff = omega_old(1);
keep_new = omega_new < old_cutoff;

omega_source = [omega_new(keep_new); omega_old];
A_source = cat(1, A_new(keep_new,:,:), A_old);
B_source = cat(1, B_new(keep_new,:,:), B_old);

% Remove any accidental duplicate frequencies while preserving sorted order.
[omega_source, unique_idx] = unique(omega_source, 'sorted');
A_source = A_source(unique_idx,:,:);
B_source = B_source(unique_idx,:,:);

assert(all(diff(omega_source) > 0), 'Merged source frequency vector is not strictly increasing.');
assert(omega_min_final >= omega_source(1), ...
    'Final omega_min is below the lowest calculated frequency.');

%% Define intended final power-law grid
omega_max_final = omega_old(end);
x = linspace(0, 1, n_final).';
omega_final = omega_min_final + ...
    (omega_max_final - omega_min_final) .* x.^power_exponent;

%% Interpolate onto final grid
n_modes = size(A_source, 2);
A_final = zeros(n_final, n_modes, n_modes);
B_final = zeros(n_final, n_modes, n_modes);

for i = 1:n_modes
    for j = 1:n_modes
        A_final(:,i,j) = interp1(omega_source, A_source(:,i,j), ...
            omega_final, 'pchip');
        B_final(:,i,j) = interp1(omega_source, B_source(:,i,j), ...
            omega_final, 'pchip');
    end
end

assert(all(isfinite(A_final), 'all'), 'Non-finite values found in interpolated added mass.');
assert(all(isfinite(B_final), 'all'), 'Non-finite values found in interpolated radiation damping.');

%% Build output in the same basic format as Script 05
hydrodynamic_coefficients = H_old;
hydrodynamic_coefficients.description = ...
    'Merged low-frequency extension and original radiation coefficients, interpolated onto final power-law grid.';
hydrodynamic_coefficients.omega = omega_final;
hydrodynamic_coefficients.added_mass = A_final;
hydrodynamic_coefficients.radiation_damping = B_final;
hydrodynamic_coefficients.matrix_order = 'omega, influenced_dof, radiating_dof';
hydrodynamic_coefficients.omega_source = ...
    'Merged calculated values interpolated onto an explicit power-law grid.';
hydrodynamic_coefficients.source_old_file = old_file;
hydrodynamic_coefficients.source_low_frequency_file = new_file;
hydrodynamic_coefficients.source_omega = omega_source;
hydrodynamic_coefficients.source_added_mass = A_source;
hydrodynamic_coefficients.source_radiation_damping = B_source;
hydrodynamic_coefficients.final_grid_omega_min = omega_min_final;
hydrodynamic_coefficients.final_grid_omega_max = omega_max_final;
hydrodynamic_coefficients.final_grid_n = n_final;
hydrodynamic_coefficients.final_grid_exponent = power_exponent;
hydrodynamic_coefficients.n_omega = n_final;
hydrodynamic_coefficients.source_script = mfilename;

save(out_file, 'hydrodynamic_coefficients', '-v7.3');

fprintf('\nMerged source range: %.8g .. %.8g rad/s, N = %d\n', ...
    omega_source(1), omega_source(end), numel(omega_source));
fprintf('Final power-law grid: %.8g .. %.8g rad/s, N = %d, exponent = %.3g\n', ...
    omega_final(1), omega_final(end), numel(omega_final), power_exponent);
fprintf('Wrote: %s\n', out_file);

%% Simple diagnostics
if make_plots
    pairs = [1 1; 2 2; 3 3];
    pairs = pairs(all(pairs <= n_modes, 2), :);

    for k = 1:size(pairs,1)
        i = pairs(k,1);
        j = pairs(k,2);

        figure('Name', sprintf('Added mass %d,%d', i, j));
        plot(omega_source, A_source(:,i,j), 'o', 'DisplayName', 'calculated');
        hold on;
        plot(omega_final, A_final(:,i,j), '-', 'DisplayName', 'final grid');
        grid on;
        xlabel('\omega [rad/s]');
        ylabel(sprintf('A_{%d%d}', i, j));
        legend('Location', 'best');

        figure('Name', sprintf('Radiation damping %d,%d', i, j));
        plot(omega_source, B_source(:,i,j), 'o', 'DisplayName', 'calculated');
        hold on;
        plot(omega_final, B_final(:,i,j), '-', 'DisplayName', 'final grid');
        grid on;
        xlabel('\omega [rad/s]');
        ylabel(sprintf('B_{%d%d}', i, j));
        legend('Location', 'best');
    end
end

%% Local function
function X = local_frequency_first(X, n_omega)
% Normalize a 3-D array to (frequency, influenced mode, radiating mode).
    assert(ndims(X) == 3, 'Expected a three-dimensional coefficient array.');

    if size(X,1) == n_omega
        return;
    elseif size(X,3) == n_omega
        X = permute(X, [3 1 2]);
    else
        error('Cannot identify frequency dimension in array of size %s.', mat2str(size(X)));
    end
end
