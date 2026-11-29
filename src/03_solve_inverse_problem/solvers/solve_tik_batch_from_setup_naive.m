function [Shat, resnorm, traceH] = solve_tik_batch_from_setup_naive( ...
    setup, lam, use_nonnegative_clipping, compute_traceH)

    if nargin < 4
        compute_traceH = true;
    end

    K = setup.K;
    Nb = setup.Nb;

    Msys = setup.Wbig + lam * setup.Lreg + 1e-12 * speye(K*Nb);
    x = real(Msys \ setup.rhs_big);

    if use_nonnegative_clipping
        x = max(x,0);
    end

    Shat = reshape(x, Nb, K).';
    resnorm = norm(setup.Ablk*x - setup.b_big);

    if compute_traceH
        Hhat = Msys \ setup.Wbig;
        traceH = full(trace(Hhat));
    else
        traceH = NaN;
    end
end