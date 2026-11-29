function dofs = fcn_sensor_placement_avoid_nodes(Phi_use, x, n_sensors, banned_idx)
%FCN_SENSOR_PLACEMENT_AVOID_NODES  Place sensors away from nodal points.
%
% Matches original sensor_placement(...,'nodal') behavior:
%   - score = sum(abs(Phi_use),2)
%   - split domain into n_sensors equal bins (in x)
%   - pick best score per bin
%   - fill any gaps with global best remaining
%
% Inputs:
%   Phi_use     [N x m] mode shape matrix (restricted to selected modes)
%   x           [N x 1] coordinates (if not physical, pass (1:N)')
%   n_sensors   number of sensors to place
%   banned_idx  indices to exclude (optional)
%
% Output:
%   dofs        [n_sensors x 1] selected indices (sorted ascending)

[N, ~] = size(Phi_use);

if n_sensors < 0 || n_sensors > N
    error("n_sensors must be between 0 and N.");
end
if n_sensors == 0
    dofs = [];
    return;
end

if nargin < 2 || isempty(x)
    x = (1:N).';
else
    x = x(:);
end
if numel(x) ~= N
    error("x must have length N (size(Phi_use,1)).");
end

banned = false(N,1);
if nargin >= 4 && ~isempty(banned_idx)
    banned(banned_idx) = true;
end

scores = sum(abs(Phi_use), 2);
scores(banned) = -Inf;

% Equal-length bins in x
edges = linspace(min(x), max(x), n_sensors + 1);

dofs = zeros(1, n_sensors);

for i = 1:n_sensors
    if i < n_sensors
        bin_mask = (x >= edges(i)) & (x < edges(i+1));
    else
        bin_mask = (x >= edges(i)) & (x <= edges(i+1));
    end

    bin_indices = find(bin_mask & ~banned);

    if isempty(bin_indices)
        continue;
    end

    [~, j] = max(scores(bin_indices));
    dofs(i) = bin_indices(j);
end

% Fill missing bins with global best remaining
picked = dofs(dofs > 0);
remaining = setdiff(1:N, picked);
remaining = remaining(~banned(remaining));

if any(dofs == 0)
    [~, order] = sort(scores(remaining), 'descend');
    nFill = sum(dofs == 0);
    dofs(dofs == 0) = remaining(order(1:nFill));
end

dofs = sort(dofs(:));
end
