function [x_smooth, info] = run_sbe_rw_adaptive(setup, q0, sigma2, o)
% RUN_SBE_RW_ADAPTIVE  AR(1) SBE with a smoothing strength q_k per line,
% estimated from the innovations (Section 5.2 of the paper; Scripts 09, 10).
%
%   [x_smooth, info] = run_sbe_rw_adaptive(setup, q0, sigma2, o)
%
% Two passes, both linear in the number of lines K:
%   1. Forward filter with the fixed q0. At every line the raw estimate
%          qraw_k = ( nu_k'nu_k / sigma2 - tr(A F P F' A') - tr(R) ) / tr(A A')
%      matches the size of the innovation of the DATA rows to its predicted
%      covariance (covariance matching, Mehra 1970); A = data rows of line k.
%   2. qraw is smoothed over o.window neighbouring lines (in log), limited to
%      [o.lo, o.hi] * q0 and, if o.relax_only, never below q0. The filter and
%      RTS smoother are then run with Q_k = q_k I.
% In pass 1 the heading rows keep the weight sqrt(1/q0). In the final pass
% they use q_k as well if o.tie_head (the paper setting, cfg.noise_study.
% cm_tie_head = true), so that q_k scales both smoothings.
%
% Inputs
%   setup   from prepare_sbe_rw_setup
%   q0      the fixed q (e.g. chosen by the discrepancy principle)
%   sigma2  noise scale in the units of setup.Rk_cell (e.g. the profiled
%           sigma^2 of the fixed run, profiled_loglik)
%   o       struct: window (9), lo (0.1), hi (1e3), relax_only (true),
%           noise_var ([]): K x 1 expected noise variance PER DATA ENTRY of
%           each line, in the units of the data (e.g. from the Wishart
%           sampling error, (tr S_k)^2 / N / n_k).
%           n_iter (1): number of updates. With n_iter > 1 pass 1 is repeated
%           with the q_k of the previous update until max|log(q_new/q_old)|
%           < tol (1e-2); the fixed point is independent of the start up to
%           the limits, and close to the maximum-likelihood q_k (Mehra 1970).
%           damping (0.5): from the second update on, q_k moves only part of
%           the way, q = q_new^(1-d) q_old^d (log scale); without it the
%           repeated update swings between two states.
%           tol_x (1e-3): also stop when the estimate changes by less than
%           tol_x (relative, Frobenius) between updates.
%           tie_head (false): if true, the final filter and smoother use q_k
%           also for the heading rows (q_k^(-1/2) Dbeta), so that one q_k per
%           line scales both smoothings, as the fixed prior of the paper does.
%           no_adapt (false): no update; filter and smoother with q_init over
%           frequency and q0 for the heading rows (two separate fixed q's).
%           q_init ([]): K x 1 start (default q0 * ones). q_ref ([]): the q
%           the limits lo, hi refer to (default q0). If given, the noise part
%           of the innovation is taken from it instead of from the uniform
%           sigma2, which the likelihood assumes:
%             qraw_k = ( nu'nu - noise_var_k n_k - sigma2 tr(A F P F' A') )
%                      / ( sigma2 tr(A A') )
%
% Outputs
%   x_smooth  K x Nb smoothed estimate (not clipped)
%   info      .q (K x 1) used, .qraw (K x 1) raw estimates, .q0, .opts,
%             .n_iter updates done, .converged, .x_path{i} estimate with the
%             q_k used before update i (x_path{1} = fixed q0), .q_path{i}

    if nargin < 4, o = struct(); end
    d = struct('window', 9, 'lo', 0.1, 'hi', 1e3, 'relax_only', true, 'noise_var', [], ...
        'n_iter', 1, 'tol', 1e-2, 'q_init', [], 'q_ref', [], 'damping', 0.5, 'tol_x', 1e-3, 'no_adapt', false, 'tie_head', false);
    f = fieldnames(d);
    for i = 1:numel(f)
        if ~isfield(o, f{i}), o.(f{i}) = d.(f{i}); end
    end
    K = setup.K;

    qr = o.q_ref; if isempty(qr), qr = q0; end
    qcur = o.q_init; if isempty(qcur), qcur = q0 * ones(K, 1); end
    qcur = qcur(:);
    if o.no_adapt
        % fixed smoothing: q_k = q_init over frequency, q0 for the heading rows.
        % REVISION 20: also returns the smoothed covariance (info.P, units of
        % the noise scale) and the profiled noise scale (info.sigma2).
        qh = q0; if o.tie_head, qh = qcur; end
        [x_smooth, P_s, ~, s2] = local_filter_smoother(setup, qcur, qh, sigma2, false, []);
        info = struct('q', qcur, 'q0', q0, 'opts', o, 'P', P_s, 'sigma2', s2);
        return;
    end
    x_path = {}; q_path = {}; converged = false;
    for it = 1:o.n_iter
        % ---- filter (and smoother) with the current q_k, collect raw estimates
        [x_cur, ~, qraw] = local_filter_smoother(setup, qcur, q0, sigma2, true, o.noise_var);
        x_path{it} = x_cur; q_path{it} = qcur; %#ok<AGROW>
        % the estimate no longer changes (q_k may still swing on a few lines
        % where the data hardly depend on it)
        if it > 1 && norm(x_cur - x_path{it-1}, 'fro') < o.tol_x * norm(x_cur, 'fro')
            q = qcur; converged = true; break;
        end
        % ---- smooth and limit -------------------------------------------
        lq = log(max(qraw, o.lo * qr));
        if o.window > 1, lq = movmean(lq, o.window, 'Endpoints', 'shrink'); end
        q = exp(lq);
        q = min(max(q, o.lo * qr), o.hi * qr);
        if o.relax_only, q = max(q, q0); end
        if it > 1 || ~isempty(o.q_init)
            % damped update in log scale (undamped repeats swing between two states)
            q = exp((1 - o.damping) * log(q) + o.damping * log(qcur));
        end
        dq = max(abs(log(q ./ qcur)));
        qcur = q;
        if o.n_iter > 1 && dq < o.tol, converged = true; break; end
    end

    % ---- final filter and smoother with q_k -------------------------------
    qh = q0; if o.tie_head, qh = q; end
    x_smooth = local_filter_smoother(setup, q, qh, sigma2, false, []);

    info = struct('q', q, 'qraw', qraw, 'q0', q0, 'opts', o, 'n_iter', it, ...
        'converged', converged, 'x_path', {x_path}, 'q_path', {q_path});
end

function [x_s, P_s, qraw, s2hat] = local_filter_smoother(setup, q, q_head, sigma2, collect, noise_var)
    K = setup.K; Nb = setup.Nb; F = setup.F;
    x_pred = zeros(Nb, K); x_filt = zeros(Nb, K);
    P_pred = zeros(Nb, Nb, K); P_filt = zeros(Nb, Nb, K);
    qraw = nan(K, 1);
    x_prev = setup.x0(:); P_prev = setup.P0;
    ssum = 0; nsum = 0;      % REVISION 20: profiled noise scale, sum nu' S^-1 nu / sum n_z
    has_head = isfield(setup, 'Dbeta') && ~isempty(setup.Dbeta);
    for k = 1:K
        Ad = setup.Acell{k}; zd = setup.bcell{k}; Rd = setup.Rk_cell{k};
        A = Ad; z = zd; R = Rd;
        if has_head
            nd = size(setup.Dbeta, 1);
            qh = q_head(min(k, numel(q_head)));
            A = [Ad; sqrt(1/qh) * setup.Dbeta];
            z = [zd; zeros(nd, 1)];
            R = blkdiag(Rd, eye(nd));
        end
        Pfp = F * P_prev * F';                       % predicted, without Q
        xk_pred = F * x_prev;
        if collect
            nu = zd - Ad * xk_pred;
            if isempty(noise_var)
                num = (nu.' * nu) / sigma2 - trace(Ad * Pfp * Ad.') - trace(Rd);
                qraw(k) = num / max(trace(Ad * Ad.'), realmin);
            else
                num = nu.' * nu - noise_var(k) * numel(zd) - sigma2 * trace(Ad * Pfp * Ad.');
                qraw(k) = num / max(sigma2 * trace(Ad * Ad.'), realmin);
            end
        end
        Pk_pred = Pfp + q(k) * eye(Nb);
        Pk_pred = 0.5 * (Pk_pred + Pk_pred') + 1e-12 * eye(Nb);
        S = A * Pk_pred * A' + R;
        S = 0.5 * (S + S') + 1e-10 * eye(size(S, 1));
        G = (Pk_pred * A') / S;
        nuf = z - A * xk_pred;
        ssum = ssum + real(nuf' * (S \ nuf)); nsum = nsum + numel(z);
        x_post = xk_pred + G * (z - A * xk_pred);
        IK = eye(Nb) - G * A;
        P_post = IK * Pk_pred * IK' + G * R * G';
        P_post = 0.5 * (P_post + P_post') + 1e-12 * eye(Nb);
        x_pred(:, k) = xk_pred; P_pred(:, :, k) = Pk_pred;
        x_filt(:, k) = real(x_post); P_filt(:, :, k) = P_post;
        x_prev = x_filt(:, k); P_prev = P_post;
    end
    xs = x_filt; P_s = P_filt;
    for k = K-1:-1:1
        C = (P_filt(:, :, k) * F') / P_pred(:, :, k+1);
        xs(:, k) = x_filt(:, k) + C * (xs(:, k+1) - x_pred(:, k+1));
        P_s(:, :, k) = P_filt(:, :, k) + C * (P_s(:, :, k+1) - P_pred(:, :, k+1)) * C';
    end
    x_s = xs.';
    s2hat = ssum / max(nsum, 1);
end
