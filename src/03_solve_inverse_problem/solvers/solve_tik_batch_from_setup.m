function [Shat, resnorm, traceH, info] = solve_tik_batch_from_setup( ...
    setup, lam, use_nonnegative_clipping, compute_traceH)
% SOLVE_TIK_BATCH_FROM_SETUP  One structured Tik-1/Tik-2 solve for one lambda.
%
% REWRITTEN (revision):
%   - One sparse Cholesky factorisation of the banded matrix M(lambda) with
%     a fill-reducing permutation; the solve and the trace reuse it.
%   - The GCV trace tr(M^-1 * C) is estimated with Hutchinson probes
%     (setup.probes) instead of forming M \ Wbig, which created a dense
%     (K*Nb) x (K*Nb) matrix and dominated the run time.
%   - Optional initial-state prior on the first frequency block,
%     (p0 + 1/lambda)^(-1) * I, which makes Tik-1 identical to SBE AR(1)
%     with rho = 1, q = 1/lambda, P0 = p0*I.
%   - No 1e-12 jitter unless the factorisation fails.
%   - info.logdetM is returned for marginal-likelihood selection.

    if nargin < 4
        compute_traceH = true;
    end

    K = setup.K;
    Nb = setup.Nb;
    N = K*Nb;
    opts = setup.opts;

    M = setup.Cblk + lam * setup.Lreg;

    if opts.tik_initial_prior
        q = 1/lam;
        if setup.order == 1
            % Prior on s_1 implied by the filter: N(0, rho^2*p0 + q).
            d0 = 1 / (setup.rho^2 * opts.p0 + q);
            M = M + sparse(1:Nb, 1:Nb, d0, N, N);
        else
            % REVISION 4: joint prior on (s_1, s_2) implied by the AR(2)
            % filter with s_0, s_-1 ~ N(0, p0) and s_k = a1 s_(k-1) +
            % a2 s_(k-2) + w_k, w_k ~ N(0, q). The difference rows of
            % Lreg start at k = 3, so the second-difference operator has a
            % 2-dimensional null space; the old prior on s_1 alone left one
            % direction free, which broke Tik-2 (and its equivalence with
            % SBE AR(2)) where the low-frequency data are uninformative.
            r = setup.ar2_r;
            a1 = 2*r; a2 = -r^2; p0 = opts.p0;
            V1  = (a1^2 + a2^2) * p0 + q;
            C10 = a1 * p0;                              % Cov(s_1, s_0)
            C12 = a1 * V1 + a2 * C10;                   % Cov(s_1, s_2)
            V2  = a1^2 * V1 + a2^2 * p0 + 2*a1*a2*C10 + q;
            P12 = inv([V1 C12; C12 V2]);                % 2x2 precision
            M = M + local_embed(kron(sparse(P12), speye(Nb)), N);
        end
    end

    [R, flag, p] = chol(M, 'vector');
    info = struct('jitter', 0, 'logdetM', NaN);

    if flag ~= 0
        % Not numerically positive definite (lambda tiny and C singular).
        jitter = 1e-12 * full(mean(diag(M)));
        warning('solve_tik_batch_from_setup:jitter', ...
            'Cholesky failed at lambda = %.3e; adding jitter %.3e.', lam, jitter);
        M = M + jitter * speye(N);
        [R, flag, p] = chol(M, 'vector');
        info.jitter = jitter;
        if flag ~= 0
            error('Cholesky failed even after jitter at lambda = %.3e.', lam);
        end
    end

    x = zeros(N,1);
    x(p) = R \ (R.' \ setup.rhs_big(p));
    info.logdetM = 2*sum(log(full(diag(R))));

    % Residual of the (whitened) data misfit, frequency by frequency.
    res_sq = 0;
    for k = 1:K
        xk = x((k-1)*Nb + (1:Nb));
        r = setup.Acell{k} * xk - setup.bcell{k};
        res_sq = res_sq + r.'*r;
    end
    resnorm = sqrt(res_sq);

    traceH = NaN;
    if compute_traceH
        switch char(opts.tik_trace)
            case "hutchinson"
                Z = setup.probes;
                Y = setup.Cblk * Z;
                W = zeros(size(Y));
                W(p,:) = R \ (R.' \ Y(p,:));
                traceH = mean(sum(Z .* W, 1));
            case "exact_dense"
                % Only for small problems / verification.
                traceH = full(trace(M \ full(setup.Cblk)));
            case "none"
                traceH = NaN;
            otherwise
                error('Unknown tik_trace option: %s', opts.tik_trace);
        end
    end

    if use_nonnegative_clipping
        x = max(x, 0);
    end

    Shat = reshape(x, Nb, K).';
end

function B = local_embed(Bsmall, N)
    % Place a small sparse matrix in the top-left corner of an N x N matrix.
    [i, j, v] = find(Bsmall);
    B = sparse(i, j, v, N, N);
end
