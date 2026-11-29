function t = time_repeats(fun, n_repeat)
% TIME_REPEATS  Time fun() n_repeat times after one warm-up call.
%
% Returns a struct with the median, interquartile range and all samples [s].
% The warm-up call removes JIT/first-call overhead from the statistics.

    if nargin < 2 || isempty(n_repeat)
        n_repeat = 10;
    end

    fun();                       % warm-up, not timed

    samples = zeros(n_repeat,1);
    for i = 1:n_repeat
        t0 = tic;
        fun();
        samples(i) = toc(t0);
    end

    s = sort(samples);
    t = struct();
    t.samples = samples;
    t.median = median(samples);
    t.q25 = local_quantile(s, 0.25);
    t.q75 = local_quantile(s, 0.75);
    t.iqr = t.q75 - t.q25;
    t.n_repeat = n_repeat;
end

function v = local_quantile(s, p)
    % Linear-interpolation quantile without the Statistics Toolbox.
    n = numel(s);
    if n == 1
        v = s;
        return;
    end
    h = (n - 1) * p + 1;
    lo = floor(h);
    hi = min(lo + 1, n);
    v = s(lo) + (h - lo) * (s(hi) - s(lo));
end
