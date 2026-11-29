function [ll, sigma2_hat] = profiled_loglik(ll_parts)
% PROFILED_LOGLIK  Innovation log-likelihood with the noise scale profiled out.
%
% The filter is run with Sigma_k = I and process variance q. If the true
% observation covariance is sigma^2 * I and the process variance sigma^2 * q,
% the estimate is unchanged and the innovation covariance is sigma^2 * S_k.
% Maximising over sigma^2 analytically gives
%     sigma2_hat = sum_k e_k' S_k^-1 e_k / M,       M = sum_k m_k
%     ll         = -1/2 * ( sum_k log det S_k + M * log(sigma2_hat) )   (+ const)
% Selecting q by this ll is "maximum likelihood" without having to know the
% noise level, which the plain likelihood (Sigma_k = I) silently assumes.
%
% ll_parts: [K x 3] = [log det S_k, e_k' S_k^-1 e_k, m_k] from the SBE runs.

    % REVISION 3: a numerically failed filter run (NaN parts) is invalid.
    if any(~isfinite(ll_parts(:)))
        ll = -Inf; sigma2_hat = NaN;
        return;
    end
    logdetS = ll_parts(:,1);
    nis = ll_parts(:,2);
    M = sum(ll_parts(:,3));
    sigma2_hat = sum(nis) / M;
    if ~(sigma2_hat > 0)
        ll = -Inf;
        return;
    end
    ll = -0.5 * (sum(logdetS) + M * log(sigma2_hat));
end
