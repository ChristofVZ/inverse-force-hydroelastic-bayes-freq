function [x_smooth, info] = sbe_rw_local_ml(setup, q0, sigma2, o)
% SBE_RW_LOCAL_ML  AR(1) SBE with a smoothing strength q_k per frequency line,
% chosen by the likelihood of the data near that line. As in the paper, q_k
% scales BOTH the smoothing over frequency (process noise q_k I) and over
% heading (heading rows q_k^(-1/2) Dbeta); only its value varies with k.
%
%   [x_smooth, info] = sbe_rw_local_ml(setup, q0, sigma2, o)
%
% Pass 1: filter with the fixed q0. At every line k, and for every candidate
%   q = q0 * o.grid_rel, the log-likelihood of the observations of line k
%   given lines 1..k-1 is computed (the state of the q0 filter is used as
%   the past):
%       ll_k(q) = -1/2 ( log det S_k(q) + nu_k' S_k(q)^-1 nu_k / sigma2 )
%   ll_k is summed over o.window neighbouring lines and q_k = argmax.
% Pass 2: filter and RTS smoother with q_k.
% The noise model is the one in setup.Rk_cell (equal, or Wishart if set).
%
% Inputs: q0 (start, e.g. the global maximum-likelihood q), sigma2 (profiled
%   noise scale at q0), o.grid_rel (logspace(-2, 3, 21)), o.window (9).
% Outputs: x_smooth (K x Nb), info.q (K x 1), info.ll (K x numel(grid)).

    if nargin < 4, o = struct(); end
    if ~isfield(o, 'grid_rel'), o.grid_rel = logspace(-2, 3, 21); end
    if ~isfield(o, 'window'), o.window = 9; end
    K = setup.K; Nb = setup.Nb; F = setup.F; G = q0 * o.grid_rel(:).'; nG = numel(G);
    has_head = isfield(setup, 'Dbeta') && ~isempty(setup.Dbeta);

    % ---- pass 1: likelihood of every line for every candidate q -----------
    ll = zeros(K, nG);
    x = setup.x0(:); P = setup.P0;
    for k = 1:K
        xp = F * x; Pf = F * P * F';
        [A, z, R] = local_obs(setup, k, has_head);
        for j = 1:nG
            [Ak, Rk] = local_scale(A, R, setup, has_head, G(j));
            Pp = Pf + G(j) * eye(Nb);
            S = Ak * Pp * Ak' + Rk; S = 0.5 * (S + S') + 1e-10 * eye(size(S, 1));
            [U, flag] = chol(S);
            if flag ~= 0, ll(k, j) = -Inf; continue; end
            nu = z - Ak * xp; w = U' \ nu;
            ll(k, j) = -0.5 * (2 * sum(log(diag(U))) + (w' * w) / sigma2);
        end
        % advance the q0 filter
        [Ak, Rk] = local_scale(A, R, setup, has_head, q0);
        [x, P] = local_update(xp, Pf + q0 * eye(Nb), Ak, z, Rk);
    end

    % ---- choose q_k --------------------------------------------------------
    lls = ll;
    if o.window > 1, lls = movsum(ll, o.window, 1, 'Endpoints', 'shrink'); end
    [~, jk] = max(lls, [], 2);
    q = G(jk).';

    % ---- pass 2: filter and smoother with q_k ------------------------------
    xp_all = zeros(Nb, K); xf_all = zeros(Nb, K);
    Pp_all = zeros(Nb, Nb, K); Pf_all = zeros(Nb, Nb, K);
    x = setup.x0(:); P = setup.P0;
    for k = 1:K
        xp = F * x; Pp = F * P * F' + q(k) * eye(Nb); Pp = 0.5 * (Pp + Pp') + 1e-12 * eye(Nb);
        [A, z, R] = local_obs(setup, k, has_head);
        [Ak, Rk] = local_scale(A, R, setup, has_head, q(k));
        [x, P] = local_update(xp, Pp, Ak, z, Rk);
        xp_all(:, k) = xp; Pp_all(:, :, k) = Pp; xf_all(:, k) = x; Pf_all(:, :, k) = P;
    end
    xs = xf_all;
    for k = K-1:-1:1
        C = (Pf_all(:, :, k) * F') / Pp_all(:, :, k+1);
        xs(:, k) = xf_all(:, k) + C * (xs(:, k+1) - xp_all(:, k+1));
    end
    x_smooth = xs.';
    info = struct('q', q, 'll', ll, 'grid', G, 'q0', q0);
end

function [A, z, R] = local_obs(setup, k, has_head)
    A = setup.Acell{k}; z = setup.bcell{k}; R = setup.Rk_cell{k};
    if has_head
        nd = size(setup.Dbeta, 1);
        z = [z; zeros(nd, 1)];
        R = blkdiag(R, eye(nd));
    end
end

function [Ak, Rk] = local_scale(A, R, setup, has_head, q)
    Ak = A; Rk = R;
    if has_head, Ak = [A; sqrt(1/q) * setup.Dbeta]; end
end

function [x, P] = local_update(xp, Pp, A, z, R)
    S = A * Pp * A' + R; S = 0.5 * (S + S') + 1e-10 * eye(size(S, 1));
    Kg = (Pp * A') / S;
    x = real(xp + Kg * (z - A * xp));
    IK = eye(numel(xp)) - Kg * A;
    P = IK * Pp * IK' + Kg * R * Kg'; P = 0.5 * (P + P') + 1e-12 * eye(numel(xp));
end
