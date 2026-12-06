% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = cumulative_sums_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    s_vals = 2 * x - 1;

    p_fwd = cusum_p(s_vals, n);
    p_bwd = cusum_p(fliplr(s_vals), n);
    p_val = min(p_fwd, p_bwd);
    passed = p_val >= alpha;
end

function p = cusum_p(seq, n)
    z = max(abs(cumsum(seq)));
    if z == 0
        p = 1; return;
    end
    sqrt_n = sqrt(n);
    norm_cdf = @(v) 0.5 * erfc(-v / sqrt(2));

    start1 = floor((-n / z + 1) / 4);
    end1 = floor((n / z - 1) / 4);
    sum1 = 0;
    for k = start1:end1
        sum1 = sum1 + norm_cdf((4*k + 1)*z/sqrt_n) - norm_cdf((4*k - 1)*z/sqrt_n);
    end

    start2 = floor((-n / z - 3) / 4);
    end2 = floor((n / z - 1) / 4);
    sum2 = 0;
    for k = start2:end2
        sum2 = sum2 + norm_cdf((4*k + 3)*z/sqrt_n) - norm_cdf((4*k + 1)*z/sqrt_n);
    end

    p = 1 - sum1 + sum2;
end
