function [x_smoother, ll_k, ll_parts, P_smooth_x] = run_sbe_directional_ar2_precomputed( ...
    setup, q, use_nonnegative_clipping)
% REVISION 3: 4th output P_smooth_x (Nb x Nb x K), the smoothed posterior
% covariance of the spectrum at each line (first block of the augmented
% state), for Sigma_k = I. Multiply by sigma^2 for the posterior covariance.

    K = setup.K;
    Nb = setup.Nb;
    Nx = setup.Nx;
    Astate = setup.Astate;

    Q = zeros(Nx);
    Q(1:Nb,1:Nb) = q * eye(Nb);
    Q(Nb+1:end, Nb+1:end) = 1e-16 * eye(Nb);

    x_pred = zeros(Nx, K);
    x_filt = zeros(Nx, K);
    P_pred = zeros(Nx, Nx, K);
    P_filt = zeros(Nx, Nx, K);
    ll_k   = zeros(K,1);
    ll_parts = zeros(K,3);

    x_prev = setup.x0_aug(:);
    P_prev = setup.P0_aug;

    for k = 1:K
        A = setup.Acell{k};
        z = setup.bcell{k};
        Rk = setup.Rk_cell{k};
        % REVISION 8: direction smoothing as pseudo-observations (see RW).
        if isfield(setup, 'Dbeta') && ~isempty(setup.Dbeta)
            nd = size(setup.Dbeta, 1);
            A = [A; sqrt(1/q) * setup.Dbeta];
            z = [z; zeros(nd, 1)];
            Rk = blkdiag(Rk, eye(nd));
        end

        C = [A, zeros(size(A,1), Nb)];

        xk_pred = Astate * x_prev;
        Pk_pred = Astate * P_prev * Astate' + Q;
        Pk_pred = 0.5*(Pk_pred + Pk_pred');
        Pk_pred = Pk_pred + 1e-10 * eye(Nx);

        x_pred(:,k) = xk_pred;
        P_pred(:,:,k) = Pk_pred;

        innov = z - C*xk_pred;

        Sk = C*Pk_pred*C' + Rk;
        Sk = 0.5*(Sk + Sk');
        Sk = Sk + 1e-10 * eye(size(Sk,1));

        Kk = (Pk_pred * C') / Sk;

        xk_post = xk_pred + Kk * innov;

        I = eye(Nx);
        Pk_post = (I - Kk*C) * Pk_pred;
        Pk_post = Pk_post*(I - Kk*C)' + Kk*Rk*Kk';
        Pk_post = 0.5*(Pk_post + Pk_post');
        Pk_post = Pk_post + 1e-10 * eye(Nx);

        if use_nonnegative_clipping
            xk_post(1:Nb) = max(real(xk_post(1:Nb)), 0);
            xk_post(Nb+1:end) = real(xk_post(Nb+1:end));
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

    x_smooth = zeros(Nx, K);
    P_smooth = zeros(Nx, Nx, K);

    x_smooth(:,K) = x_filt(:,K);
    P_smooth(:,:,K) = P_filt(:,:,K);

    for k = K-1:-1:1
        Pf = P_filt(:,:,k);
        Pp = P_pred(:,:,k+1);

        Ck = (Pf * Astate') / Pp;

        x_smooth(:,k) = x_filt(:,k) + Ck * (x_smooth(:,k+1) - x_pred(:,k+1));
        P_smooth(:,:,k) = Pf + Ck * (P_smooth(:,:,k+1) - Pp) * Ck';
        P_smooth(:,:,k) = 0.5*(P_smooth(:,:,k) + P_smooth(:,:,k)');
        P_smooth(:,:,k) = P_smooth(:,:,k) + 1e-10*eye(Nx);
    end

    x_smoother = x_smooth(1:Nb,:).';
    P_smooth_x = P_smooth(1:Nb, 1:Nb, :);

    if use_nonnegative_clipping
        x_smoother = max(real(x_smoother), 0);
    else
        x_smoother = real(x_smoother);
    end
end