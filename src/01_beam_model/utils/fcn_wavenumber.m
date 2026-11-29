function k = fcn_wavenumber(omega, g, depth)
%FCN_WAVENUMBER Solve dispersion relation for wavenumber k(omega).
%   Deep water: k = omega^2/g
%   Finite depth: omega^2 = g k tanh(k h) solved by Newton iterations.

omega = omega(:);

if isinf(depth)
    k = (omega.^2) / g;
    return;
end

h = depth;
k = (omega.^2) / g; % initial guess (deep water)

% Newton iterations
for it = 1:50
    kh = k*h;
    t = tanh(kh);
    f = g*k.*t - omega.^2;
    df = g*(t + k*h.*(1 - t.^2));
    step = f ./ df;
    k_new = k - step;

    % Prevent non-physical values
    k_new(k_new <= 0) = 0.5*k(k_new <= 0);

    if max(abs(k_new - k)) < 1e-12 * max(1, max(abs(k)))
        k = k_new;
        break;
    end
    k = k_new;
end
end