function [tik, timing] = solve_tik_batch_directional_fair( ...
    Acell, bcell, Strue, order, lambda_list, lambda_bench, ...
    use_nonnegative_clipping, label, opts)
% SOLVE_TIK_BATCH_DIRECTIONAL_FAIR  Tik-1/Tik-2: sweep, GCV selection, timing.
%
% CHANGED (revision):
%   - opts.tik_implementation = "structured" (default) or "naive" (the
%     original code, kept only for the timing comparison).
%   - GCV uses M_total = number of real observations (Ny^2 per frequency
%     after half-vectorisation).
%   - The single-solve time is measured at the SELECTED lambda (GCV), with
%     repeats, instead of once at the geometric middle of the grid.
%   - lambda_bench is kept in the signature for compatibility but unused.

    if nargin < 9
        opts = struct();
    end
    opts = default_solver_opts(opts);
    impl = char(opts.tik_implementation);

    fprintf('\n  %s (%s) setup / assembly...\n', label, impl);
    t_setup = tic;
    switch impl
        case "structured"
            setup = prepare_tik_batch_setup(Acell, bcell, order, opts);
            solve_fun = @(lam, do_trace) solve_tik_batch_from_setup( ...
                setup, lam, use_nonnegative_clipping, do_trace);
            M_total = setup.M_total;
        case "naive"
            if isfield(opts, 'mu_beta') && opts.mu_beta > 0
                error('The naive Tikhonov implementation has no direction smoothing (mu_beta > 0).');
            end
            setup = prepare_tik_batch_setup_naive(Acell, bcell, order);
            solve_fun = @(lam, do_trace) solve_tik_batch_from_setup_naive( ...
                setup, lam, use_nonnegative_clipping, do_trace);
            M_total = setup.M_total;
        otherwise
            error('Unknown tik_implementation: %s', impl);
    end
    timing = struct();
    timing.implementation = impl;
    timing.setup = toc(t_setup);

    fprintf('  %s full parameter sweep...\n', label);
    t_sweep = tic;

    nlam = numel(lambda_list);
    K = setup.K;
    Nb = setup.Nb;

    shat_all = zeros(K, Nb, nlam);
    relerr = zeros(nlam,1);
    residual = zeros(nlam,1);
    trace_grid = nan(nlam,1);
    gcv = nan(nlam,1);
    seminorm = nan(nlam,1);

    for ilam = 1:nlam
        lam = lambda_list(ilam);
        fprintf('    %s lambda %2d / %2d = %.6e\n', label, ilam, nlam, lam);

        [Shat, resnorm, traceH] = solve_fun(lam, true);

        shat_all(:,:,ilam) = Shat;
        relerr(ilam) = norm(Shat - Strue, 'fro') / max(norm(Strue,'fro'), eps);
        residual(ilam) = resnorm;
        trace_grid(ilam) = traceH;
        gcv(ilam) = resnorm^2 / max((M_total - traceH)^2, eps);
        xv = reshape(Shat.', [], 1);
        seminorm(ilam) = sqrt(max(xv.' * (setup.Lreg * xv), 0));
    end

    timing.sweep_solve_only = toc(t_sweep);
    timing.sweep_total = timing.setup + timing.sweep_solve_only;
    timing.n_eval = nlam;
    timing.per_eval = timing.sweep_solve_only / nlam;

    [~, i_oracle] = min(relerr);
    [~, i_gcv] = min(gcv);
    i_lc = lcurve_corner(residual, seminorm);   % REVISION 2b

    % Timing of one solve (no trace) at the selected lambda.
    lam_sel = lambda_list(i_gcv);
    tsel = time_repeats(@() solve_fun(lam_sel, false), opts.n_timing_repeats);
    timing.selected_solve = tsel;
    timing.single_solve = tsel.median;
    timing.single_total = timing.setup + tsel.median;
    timing.single_relerr = relerr(i_gcv);

    tik = struct();
    tik.implementation = impl;
    tik.shat_all = shat_all;
    tik.relerr_grid = relerr;
    tik.residual_grid = residual;
    tik.trace_grid = trace_grid;
    tik.gcv_grid = gcv;
    tik.M_total = M_total;

    tik.oracle.lambda = lambda_list(i_oracle);
    tik.oracle.shat = shat_all(:,:,i_oracle);
    tik.oracle.relerr = relerr(i_oracle);
    tik.oracle.residual = residual(i_oracle);
    tik.oracle.on_grid_edge = i_oracle == 1 || i_oracle == nlam;

    tik.gcv.lambda = lam_sel;
    tik.gcv.shat = shat_all(:,:,i_gcv);
    tik.gcv.relerr = relerr(i_gcv);
    tik.gcv.residual = residual(i_gcv);
    tik.gcv.on_grid_edge = i_gcv == 1 || i_gcv == nlam;

    tik.seminorm_grid = seminorm;
    tik.lcurve.lambda = lambda_list(i_lc);
    tik.lcurve.shat = shat_all(:,:,i_lc);
    tik.lcurve.relerr = relerr(i_lc);
    tik.lcurve.on_grid_edge = i_lc == 1 || i_lc == nlam;
end
