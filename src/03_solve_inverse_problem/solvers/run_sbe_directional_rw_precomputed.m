function [x_filter, x_smoother, ll_k, ll_parts, P_smooth] = run_sbe_directional_rw_precomputed( ...
    setup, q, use_nonnegative_clipping)
% REVISION 3: 5th output P_smooth (Nb x Nb x K), the smoothed posterior
% covariance for Sigma_k = I. Multiply by the noise variance sigma^2 to get
% the posterior covariance of the spectrum.

    K = setup.K;
    Nb = setup.Nb;

    x_pred = zeros(Nb, K);
    x_filt = zeros(Nb, K);
    P_pred = zeros(Nb, Nb, K);
    P_filt = zeros(Nb, Nb, K);

    ll_k = zeros(K,1);
    ll_parts = zeros(K,3);

    F = setup.F;
    Q = q * eye(Nb);

    x_prev = setup.x0(:);
    P_prev = setup.P0;

    for k = 1:K
        A = setup.Acell{k};
        z = setup.bcell{k};
        Rk = setup.Rk_cell{k};
        I = setup.Ik_cell{k};
        % REVISION 8: direction smoothing as pseudo-observations (zero
        % target, unit noise), equal to the Tikhonov term (1/q)||Db x_k||^2.
        % The profiled likelihood then includes these rows; it is no longer
        % the evidence of the data alone (selection uses the discrepancy).
        if isfield(setup, 'Dbeta') && ~isempty(setup.Dbeta)
            nd = size(setup.Dbeta, 1);
            A = [A; sqrt(1/q) * setup.Dbeta];
            z = [z; zeros(nd, 1)];
            Rk = blkdiag(Rk, eye(nd));
        end

        xk_pred = F * x_prev;
        Pk_pred = F * P_prev * F' + Q;
        Pk_pred = 0.5 * (Pk_pred + Pk_pred');
        Pk_pred = Pk_pred + 1e-12 * eye(Nb);

        x_pred(:,k) = xk_pred;
        P_pred(:,:,k) = Pk_pred;

        innov = z - A*xk_pred;
        Sk = A*Pk_pred*A' + Rk;
        Sk = 0.5 * (Sk + Sk');
        Sk = Sk + 1e-10 * eye(size(Sk,1));

        Kk = (Pk_pred * A') / Sk;

        xk_post = xk_pred + Kk * innov;
        Pk_post = (I - Kk*A) * Pk_pred * (I - Kk*A)' + Kk*Rk*Kk';
        Pk_post = 0.5 * (Pk_post + Pk_post');
        Pk_post = Pk_post + 1e-12 * eye(Nb);

        if use_nonnegative_clipping
            xk_post = max(real(xk_post), 0);
        else
            xk_post = real(xk_post);
        end

        x_filt(:,k) = xk_post;
        P_filt(:,:,k) = Pk_post;

        [U,p] = chol(Sk);
        if p == 0
            logdetS = 2*sum(log(real(diag(U))));
        else
            % REVISION 3: S_k = A P A' + I is positive definite in exact
            % arithmetic, so a failed Cholesky means the filter has broken
            % down numerically (extreme q). Mark this q invalid instead of
            % using log(max(det, eps)), which rewarded the breakdown with a
            % large spurious likelihood and was selected by ML.
            logdetS = NaN;
        end
        nis = real(innov' * (Sk \ innov));
        ll_k(k) = -(logdetS + nis);
        % REVISION 2: parts for the profiled (noise-scale-free) likelihood.
        ll_parts(k,:) = [logdetS, nis, numel(z)];

        x_prev = xk_post;
        P_prev = Pk_post;
    end

    x_smooth = zeros(Nb, K);
    P_smooth = zeros(Nb, Nb, K);

    x_smooth(:,K) = x_filt(:,K);
    P_smooth(:,:,K) = P_filt(:,:,K);

    for k = K-1:-1:1
        Pf = P_filt(:,:,k);
        Pp = P_pred(:,:,k+1);

        Ck = (Pf * F') / Pp;

        x_smooth(:,k) = x_filt(:,k) + Ck * (x_smooth(:,k+1) - x_pred(:,k+1));
        P_smooth(:,:,k) = Pf + Ck * (P_smooth(:,:,k+1) - Pp) * Ck';
        P_smooth(:,:,k) = 0.5 * (P_smooth(:,:,k) + P_smooth(:,:,k)');
        P_smooth(:,:,k) = P_smooth(:,:,k) + 1e-12 * eye(Nb);
    end

    if use_nonnegative_clipping
        x_smooth = max(real(x_smooth), 0);
    else
        x_smooth = real(x_smooth);
    end

    x_filter = x_filt.';
    x_smoother = x_smooth.';
end