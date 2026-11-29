function U = adaptive_posterior(result, nm, mode)
% ADAPTIVE_POSTERIOR  Posterior bounds of an adaptive SBE AR(1) estimate
% (q_k per line) stored by Script 03 in result.solvers.(nm).noise_study.
% REVISION 20. The noise study stores the adaptive estimate and its q_k but
% not its covariance; one filter and smoother run with the stored q_k (same
% weights, heading rows scaled by q_k) gives the smoothed covariance P_k,
% and the noise scale is profiled from the innovations of that run.
%
%   U = adaptive_posterior(result, 'sbe_rw', 'adapt_cm')
%
% result: as saved by Script 03 (inverse grid, before any mapping to the
% absolute domain). U.sd_integrated: K x 1 posterior sd of the frequency
% spectrum; U.coverage_2sd: fraction of the lines with energy (more than 1 %
% of the peak) on which the simulated frequency spectrum lies within
% +-2 sd; U.sd: K x Nb posterior sd per heading; U.sigma2: the profiled
% noise scale.
    nm = char(nm); mode = char(mode);
    e = result.solvers.(nm).noise_study.(mode);
    A = result.inverse.Acell; b = result.inverse.bcell; o = result.solver_opts;
    Strue = double(result.truth.sdir_on_inverse_grid);
    st = prepare_sbe_rw_setup(A, b, Strue, result.case.solver.sbe_rw_a, o);
    if isfield(e, 'weighting') && strcmp(char(e.weighting), 'sampling')
        v = result.noise_study.(nm).v;
        for k = 1:numel(b), st.Rk_cell{k} = (v(k) / mean(v)) * eye(numel(b{k})); end
    end
    qk = double(e.q_k(:));
    th = true; if isfield(e, 'tie_head'), th = logical(e.tie_head); end   % REVISION 21
    ok = isfinite(qk);                       % lines outside an estimation band: NaN
    if ~all(ok)
        U = struct('sd_integrated', nan(numel(qk), 1), 'sd', [], 'coverage_2sd', NaN, 'sigma2', NaN);
        warning('adaptive_posterior: q_k has NaN lines (band); bounds not computed.');
        return;
    end
    [~, info] = run_sbe_rw_adaptive(st, e.q_start, 1, ...
        struct('no_adapt', true, 'q_init', qk, 'tie_head', th));
    beta = double(result.inverse.beta_rad(:));
    w = local_weights(beta);
    K = size(info.P, 3); Nb = size(info.P, 1); sd = zeros(K, 1); sdd = zeros(K, Nb);
    for k = 1:K
        Pk = info.sigma2 * real(info.P(:,:,k));
        sd(k) = sqrt(max(w.' * Pk * w, 0));
        sdd(k, :) = sqrt(max(diag(Pk), 0)).';
    end
    S1 = real(double(e.shat)) * w;
    S1t = Strue * w;
    sig = S1t > 0.01 * max(S1t);
    U = struct('sd_integrated', sd, 'sd', sdd, 'sigma2', info.sigma2, ...
        'coverage_2sd', mean(abs(S1(sig) - S1t(sig)) <= 2 * sd(sig)));
end

function w = local_weights(x)
    % heading cell widths, as Script 03 (local_grid_spacing)
    n = numel(x);
    if n == 1, w = 1; return; end
    e = zeros(n + 1, 1);
    e(2:n) = 0.5 * (x(1:end-1) + x(2:end));
    e(1) = x(1) - 0.5 * (x(2) - x(1)); e(end) = x(end) + 0.5 * (x(end) - x(end-1));
    w = diff(e);
end
