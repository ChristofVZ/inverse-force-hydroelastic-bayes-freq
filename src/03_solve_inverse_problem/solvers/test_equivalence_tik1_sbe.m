function report = test_equivalence_tik1_sbe()
% TEST_EQUIVALENCE_TIK1_SBE  Numerical checks for the revision.
%
%   1. Half-vectorisation leaves the Tikhonov estimate unchanged.
%   2. Structured Tik-1 (rho = 1, same weights, same initial prior)
%      equals SBE AR(1) with q = 1/lambda to rounding error.
%   3. Structured and naive Tik-1 agree (no initial prior, same lambda).
%   4. Hutchinson trace is close to the exact trace.
%   5. With smoothness across heading (mu_beta = 1, rho = 0.95): Tik-1 =
%      SBE-RW and Tik-2 = SBE-AR2 (REVISION 8).
%
% Run from a folder where the solver functions are on the path:
%   report = test_equivalence_tik1_sbe()

    rng(7, 'twister');
    K = 40; Nb = 7; Ny = 4; Nm = 4;

    % Random but physically shaped systems: columns are vec(T T^H).
    Acell = cell(K,1); bcell = cell(K,1);
    s_true = zeros(K, Nb);
    for k = 1:K
        Hk = randn(Ny, Nm) + 1i*randn(Ny, Nm);
        Ak = zeros(2*Ny^2, Nb);
        X = zeros(Ny);
        for j = 1:Nb
            t = Hk * (randn(Nm,1) + 1i*randn(Nm,1));
            a = t*t';
            Ak(:,j) = [real(a(:)); imag(a(:))];
            s_true(k,j) = exp(-((k-20)/8)^2) * (1 + 0.3*cos(j));
            X = X + s_true(k,j) * a;
        end
        E = 0.05*(randn(Ny) + 1i*randn(Ny)); E = E + E';
        B = X + E;
        Acell{k} = Ak;
        bcell{k} = [real(B(:)); imag(B(:))];
    end

    opts = default_solver_opts(struct('p0', 1e2, 'n_probe', 200, 'n_timing_repeats', 1));
    lam = 0.3;

    % --- 1. half-vectorisation -------------------------------------------
    [Ah, bh] = hermitian_halfvec_systems(Acell, bcell);
    s_full = local_tik1_dense(Acell, bcell, lam);
    s_half = local_tik1_dense(Ah, bh, lam);
    report.halfvec_max_diff = max(abs(s_full(:) - s_half(:)));

    % --- 2. Tik-1 vs SBE AR(1) on whitened systems ------------------------
    [Aw, bw] = whiten_inverse_systems(Ah, bh, "scalar_heuristic", [], opts);
    setup_t = prepare_tik_batch_setup(Aw, bw, 1, opts);
    S_tik = solve_tik_batch_from_setup(setup_t, lam, false, false);

    setup_s = prepare_sbe_rw_setup(Aw, bw, s_true, 1.0, opts);
    [~, S_sbe] = run_sbe_directional_rw_precomputed(setup_s, 1/lam, false);
    report.tik1_vs_sbe_max_diff = max(abs(S_tik(:) - S_sbe(:)));
    report.tik1_vs_sbe_rel_diff = norm(S_tik - S_sbe, 'fro') / norm(S_tik, 'fro');

    % --- 3. structured vs naive -------------------------------------------
    opts_np = opts; opts_np.tik_initial_prior = false;
    setup_np = prepare_tik_batch_setup(Aw, bw, 1, opts_np);
    S_struct = solve_tik_batch_from_setup(setup_np, lam, false, false);
    setup_nv = prepare_tik_batch_setup_naive(Aw, bw, 1);
    S_naive = solve_tik_batch_from_setup_naive(setup_nv, lam, false, false);
    report.struct_vs_naive_rel_diff = norm(S_struct - S_naive, 'fro') / norm(S_naive, 'fro');

    % --- 4. trace ----------------------------------------------------------
    [~, ~, tr_h] = solve_tik_batch_from_setup(setup_t, lam, false, true);
    opts_ex = opts; opts_ex.tik_trace = "exact_dense";
    setup_ex = prepare_tik_batch_setup(Aw, bw, 1, opts_ex);
    [~, ~, tr_e] = solve_tik_batch_from_setup(setup_ex, lam, false, true);
    report.trace_hutchinson = tr_h;
    report.trace_exact = tr_e;
    report.trace_rel_err = abs(tr_h - tr_e) / tr_e;

    % --- 5. REVISION 8: with smoothness across heading (mu = 1, rho = 0.95)
    opts_mu = opts; opts_mu.mu_beta = 1; opts_mu.beta_deg = 90:15:180;
    opts_mu.rho = 0.95; opts_mu.ar2_r = 0.95;
    st1 = prepare_tik_batch_setup(Aw, bw, 1, opts_mu);
    S_t1 = solve_tik_batch_from_setup(st1, lam, false, false);
    ss1 = prepare_sbe_rw_setup(Aw, bw, s_true, 0.95, opts_mu);
    [~, S_s1] = run_sbe_directional_rw_precomputed(ss1, 1/lam, false);
    report.tik1_vs_sbe_rw_mu_rel_diff = norm(S_t1 - S_s1, 'fro') / norm(S_t1, 'fro');
    st2 = prepare_tik_batch_setup(Aw, bw, 2, opts_mu);
    S_t2 = solve_tik_batch_from_setup(st2, lam, false, false);
    ss2 = prepare_sbe_ar2_setup(Aw, bw, s_true, 2*0.95, -0.95^2, opts_mu);
    S_s2 = run_sbe_directional_ar2_precomputed(ss2, 1/lam, false);
    report.tik2_vs_sbe_ar2_mu_rel_diff = norm(S_t2 - S_s2, 'fro') / norm(S_t2, 'fro');

    disp(report);

    function s = local_tik1_dense(A, b, lam_)
        Kk = numel(A); n = size(A{1},2);
        M = zeros(Kk*n); r = zeros(Kk*n,1);
        for kk = 1:Kk
            id = (kk-1)*n + (1:n);
            M(id,id) = A{kk}.'*A{kk};
            r(id) = A{kk}.'*b{kk};
        end
        D = kron(diff(eye(Kk),1,1), eye(n));
        s = (M + lam_*(D.'*D)) \ r;
    end
end
