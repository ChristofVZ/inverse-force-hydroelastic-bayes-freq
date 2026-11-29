function [out, timing] = solve_sbe_rw_fair( ...
    Acell, bcell, Strue, q_grid, q_bench, a, use_nonnegative_clipping, label, opts)
% SOLVE_SBE_RW_FAIR  AR(1) SBE: hyperparameter sweep, selection and timing.
%
% CHANGED (revision):
%   - opts (see default_solver_opts) is passed to the setup.
%   - The single-solve time is now measured at the SELECTED q (maximum
%     likelihood), repeated opts.n_timing_repeats times (median, IQR),
%     instead of one tic/toc at the geometric middle of the grid.
%   - q_bench is kept in the signature for compatibility but no longer used.
%   - Strue is used only for the oracle benchmark and relative errors.

    if nargin < 9
        opts = struct();
    end
    opts = default_solver_opts(opts);

    fprintf('\n  %s setup / assembly...\n', label);
    t_setup = tic;
    setup = prepare_sbe_rw_setup(Acell, bcell, Strue, a, opts);
    timing = struct();
    timing.setup = toc(t_setup);

    fprintf('  %s full parameter sweep...\n', label);
    t_sweep = tic;

    nq = numel(q_grid);
    K = size(Strue,1);
    Nb = size(Strue,2);

    shat_allq = zeros(K, Nb, nq);
    relerr = zeros(nq,1);
    loglik = zeros(nq,1);
    loglik_prof = zeros(nq,1);
    sigma2_prof = nan(nq,1);

    for iq = 1:nq
        q = q_grid(iq);
        fprintf('    %s q %2d / %2d = %.6e\n', label, iq, nq, q);

        [~, x_smooth, ll_k, ll_parts] = run_sbe_directional_rw_precomputed( ...
            setup, q, use_nonnegative_clipping);

        shat_allq(:,:,iq) = x_smooth;
        [loglik_prof(iq), sigma2_prof(iq)] = profiled_loglik(ll_parts);
        relerr(iq) = norm(x_smooth - Strue, 'fro') / max(norm(Strue,'fro'), eps);
        loglik(iq) = sum(ll_k);
    end

    timing.sweep_solve_only = toc(t_sweep);
    timing.sweep_total = timing.setup + timing.sweep_solve_only;
    timing.n_eval = nq;
    timing.per_eval = timing.sweep_solve_only / nq;

    [~, iq_best_oracle] = min(relerr);
    % REVISION 2b: select q by the likelihood with the noise scale profiled
    % out (profiled_loglik.m). The plain likelihood assumes Sigma_k = I in
    % whatever units the data have, which mis-selected q on the reference case.
    [~, iq_best_ml_plain] = max(loglik);
    [~, iq_best_ml] = max(loglik_prof);

    % Timing of one solve at the selected (ML) hyperparameter.
    q_sel = q_grid(iq_best_ml);
    tsel = time_repeats(@() run_sbe_directional_rw_precomputed( ...
        setup, q_sel, use_nonnegative_clipping), opts.n_timing_repeats);
    timing.selected_solve = tsel;
    timing.single_solve = tsel.median;
    timing.single_total = timing.setup + tsel.median;

    [x_filt, x_smooth, ll_k] = run_sbe_directional_rw_precomputed( ...
        setup, q_sel, use_nonnegative_clipping);
    timing.single_relerr = norm(x_smooth - Strue, 'fro') / max(norm(Strue,'fro'), eps);

    out = struct();
    out.setup = rmfield(setup, {'Acell', 'bcell', 'Rk_cell', 'Ik_cell'});
    out.q_grid = q_grid;
    out.shat_allq = shat_allq;
    out.relerr = relerr;
    out.loglik = loglik;
    out.loglik_profiled = loglik_prof;
    out.ml_plain.q = q_grid(iq_best_ml_plain);
    out.ml_plain.shat = shat_allq(:,:,iq_best_ml_plain);
    out.ml_plain.relerr = relerr(iq_best_ml_plain);
    out.oracle.q = q_grid(iq_best_oracle);
    out.oracle.shat = shat_allq(:,:,iq_best_oracle);
    out.oracle.relerr = relerr(iq_best_oracle);
    out.ml.q = q_sel;
    out.ml.shat = shat_allq(:,:,iq_best_ml);
    out.ml.relerr = relerr(iq_best_ml);
    out.ml.on_grid_edge = iq_best_ml == 1 || iq_best_ml == nq;
    % REVISION 3: profiled noise scale at the selected q. With the 'comet'
    % observation model this should be close to 1 if the noise model fits.
    out.ml.sigma2_hat = sigma2_prof(iq_best_ml);
    out.sigma2_prof = sigma2_prof;
    % REVISION 3: q values where the filter broke down numerically.
    out.ml.invalid_q = q_grid(~isfinite(loglik_prof));
    out.ml.n_invalid = numel(out.ml.invalid_q);
    if out.ml.n_invalid > 0
        fprintf('    %s: %d of %d q values invalid (filter breakdown), ignored by ML.\n', ...
            label, out.ml.n_invalid, nq);
    end
    out.oracle.on_grid_edge = iq_best_oracle == 1 || iq_best_oracle == nq;
    out.single.x_filt = x_filt;
    out.single.x_smooth = x_smooth;
    out.single.ll_k = ll_k;
end
