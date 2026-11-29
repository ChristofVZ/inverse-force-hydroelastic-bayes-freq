function modal = fcn_beam_modal_analysis(M, K, max_num_modes, zeta)
%FCN_BEAM_MODAL_ANALYSIS Modal analysis with scalar or per-mode damping.
%
% zeta can be:
%   scalar              -> same damping for all retained modes
%   vector length >= N  -> per-mode damping ratios

    if nargin < 4
        error('Expected 4 inputs: M, K, max_num_modes, zeta.');
    end

    if ~isscalar(max_num_modes) || max_num_modes < 1 || floor(max_num_modes) ~= max_num_modes
        error('max_num_modes must be a positive integer.');
    end

    if any(zeta(:) < 0)
        error('zeta must contain nonnegative damping ratios.');
    end

    % Generalized eigenvalue problem
    [V, D] = eig(K, M, 'vector');

    % Keep only finite positive eigenvalues
    lambda = real(D);
    for j = 1:length(lambda)
        if lambda(j) < 0
            lambda(j) = -lambda(j);
        end
    end
    valid = isfinite(lambda);
    lambda = lambda(valid);
    V = V(:, valid);

    wn = sqrt(lambda);             % rad/s
    [wn, idx] = sort(wn, 'ascend');
    Phi = V(:, idx);
    fn = wn / (2*pi);

    nkeep = min(max_num_modes, numel(fn));

    Phi = Phi(:, 1:nkeep);
    wn  = wn(1:nkeep);
    fn  = fn(1:nkeep);

    % Expand damping ratios
    if isscalar(zeta)
        zeta_keep = zeta * ones(nkeep, 1);
    else
        zeta = zeta(:);
        if numel(zeta) < nkeep
            error('zeta vector must have at least max_num_modes entries.');
        end
        zeta_keep = zeta(1:nkeep);
    end

    % Mass-normalise retained modes
    Mr = zeros(nkeep, 1);
    for i = 1:nkeep
        mi = Phi(:, i)' * M * Phi(:, i);
        Phi(:, i) = Phi(:, i) / sqrt(mi);
        Mr(i) = 1.0;
    end

    Kr = wn.^2;                    % because mass-normalised
    Cr = 2 .* zeta_keep .* wn;     % modal damping, mass-normalised

    % Physical damping matrix giving Phi' * C * Phi = diag(Cr)
    C = M * Phi * diag(Cr) * Phi' * M;

    modal = struct();
    modal.max_num_modes = max_num_modes;
    modal.nkeep = nkeep;

    modal.wn   = wn;
    modal.fn   = fn;
    modal.Phi  = Phi;

    modal.Mr   = Mr;
    modal.Kr   = Kr;
    modal.Cr   = Cr;
    modal.zeta = zeta_keep;

    modal.C    = C;
end