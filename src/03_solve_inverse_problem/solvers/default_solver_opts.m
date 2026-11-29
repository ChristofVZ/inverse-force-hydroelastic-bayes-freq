function opts = default_solver_opts(opts)
% DEFAULT_SOLVER_OPTS  Fill in solver options shared by the Tikhonov and
% sequential (SBE) solvers so that both use the same prior, weighting and
% timing protocol.
%
%   opts = default_solver_opts()        -> all defaults
%   opts = default_solver_opts(opts)    -> missing fields filled in
%
% Fields
%   p0                  Initial state variance, P0 = p0*I (paper Eq. 53).
%   x0_mode             "zero" (paper) or "oracle_first_line" (legacy only;
%                       uses the true spectrum and must not be used for
%                       reported results).
%   sigma2_floor        Floor on the per-frequency observation variance.
%   unit_R              true  -> SBE uses Sigma_k = I. Use this when the
%                                systems have been whitened with
%                                whiten_inverse_systems (recommended).
%                       false -> SBE estimates Sigma_k = sigma_k^2 I from
%                                the data (legacy behaviour).
%   n_timing_repeats    Repeats of the solve at the selected hyperparameter
%                       (median and IQR are stored).
%   tik_implementation  "structured" (sparse banded Cholesky) or "naive"
%                       (original implementation, for the timing comparison).
%   tik_trace           "hutchinson" (default), "exact_dense" (only for small
%                       problems) or "none".
%   n_probe             Number of Rademacher probes for the Hutchinson trace.
%   probe_seed          Seed for the probes (reproducibility).
%   tik_initial_prior   true -> add (p0 + 1/lambda)^(-1) I on the first
%                       frequency block, which makes Tik-1 exactly equal to
%                       SBE AR(1) with rho = 1 and q = 1/lambda.
%   rho                 Damping of the first-order batch operator, rows
%                       [-rho, 1]. Set equal to the SBE AR(1) coefficient
%                       for an exact batch twin.
%   ar2_r               Damping of the second-order batch operator, rows
%                       [r^2, -2r, 1]; matches SBE AR(2) with a1 = 2r,
%                       a2 = -r^2.

    if nargin < 1 || isempty(opts)
        opts = struct();
    end

    defaults = struct( ...
        'p0', 1e6, ...
        'x0_mode', "zero", ...
        'sigma2_floor', 1e-10, ...
        'unit_R', true, ...
        'n_timing_repeats', 10, ...
        'tik_implementation', "structured", ...
        'tik_trace', "hutchinson", ...
        'n_probe', 30, ...
        'probe_seed', 1, ...
        'tik_initial_prior', true, ...
        'rho', 1.0, ...
        'ar2_r', 1.0, ...
        'mu_beta', 0, ...          % REVISION 8: smoothness across heading (0 = off)
        'beta_deg', [], ...        % inverse headings (needed when mu_beta > 0)
        'beta_ref_deg', 15, ...
        'beta_scale', []);         % REVISION 10: per-heading scale in the direction penalty

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(opts, names{i}) || isempty(opts.(names{i}))
            opts.(names{i}) = defaults.(names{i});
        end
    end
end
