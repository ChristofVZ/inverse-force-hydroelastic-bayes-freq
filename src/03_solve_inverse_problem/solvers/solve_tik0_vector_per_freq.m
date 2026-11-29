function tik0 = solve_tik0_vector_per_freq(Acell, bcell, Strue, lambda_list, use_nonnegative_clipping, opts)
    K = numel(Acell);
    Nb = size(Strue,2);
    % REVISION 8: optional smoothness across heading, penalty
    % lambda (||s_k||^2 + ||Db s_k||^2) per line (opts.mu_beta > 0).
    Pk = eye(Nb);
    if nargin >= 6 && ~isempty(opts)
        Db = direction_difference_operator(opts, Nb);
        if ~isempty(Db), Pk = Pk + Db.' * Db; end
    end

    shat_all = zeros(K, Nb, numel(lambda_list));
    relerr = zeros(numel(lambda_list),1);
    residual = zeros(numel(lambda_list),1);
    gcv = zeros(numel(lambda_list),1);

    for ilam = 1:numel(lambda_list)
        lam = lambda_list(ilam);
        fprintf('    Tik-0 lambda %2d / %2d = %.6e\n', ilam, numel(lambda_list), lam);

        Shat = zeros(K, Nb);
        res_sq = 0;
        traceH_sum = 0;

        for k = 1:K
            Ak = Acell{k};
            bk = bcell{k};

            Mk = Ak' * Ak + lam * Pk;
            x = real(Mk \ (Ak' * bk));

            if use_nonnegative_clipping
                x = max(x,0);
            end

            Shat(k,:) = x.';
            r = Ak*x - bk;
            res_sq = res_sq + norm(r)^2;
            traceH_sum = traceH_sum + trace(Mk \ (Ak' * Ak));
        end

        shat_all(:,:,ilam) = Shat;
        relerr(ilam) = norm(Shat - Strue, 'fro') / max(norm(Strue,'fro'), eps);
        residual(ilam) = sqrt(res_sq);

        M_total = numel(bcell{1}) * K;
        gcv(ilam) = res_sq / max((M_total - traceH_sum)^2, eps);
    end

    [~, i_oracle] = min(relerr);
    [~, i_gcv] = min(gcv);

    tik0 = struct();
    tik0.shat_all = shat_all;
    tik0.relerr_grid = relerr;
    tik0.gcv_grid = gcv;
    tik0.oracle.lambda = lambda_list(i_oracle);
    tik0.oracle.shat = shat_all(:,:,i_oracle);
    tik0.oracle.relerr = relerr(i_oracle);
    tik0.oracle.residual = residual(i_oracle);
    tik0.gcv.lambda = lambda_list(i_gcv);
    tik0.gcv.shat = shat_all(:,:,i_gcv);
    tik0.gcv.relerr = relerr(i_gcv);
    tik0.gcv.residual = residual(i_gcv);
end