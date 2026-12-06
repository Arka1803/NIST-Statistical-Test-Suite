% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = approximate_entropy_test(bits, m, alpha)
    if nargin < 2 || isempty(m), m = 2; end
    if nargin < 3, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    if n == 0 || m < 1
        p_val = NaN; passed = false; return;
    end

    apen = phi_val(x, n, m) - phi_val(x, n, m + 1);
    chi_sq = 2 * n * (log(2) - apen);
    p_val = gammainc(max(chi_sq, 0) / 2, 2^(m - 1), 'upper');
    passed = p_val >= alpha;
end

function val = phi_val(x, n, k)
    padded = [x, x(1:k-1)];
    counts = zeros(1, 2^k);
    powers = 2.^(k-1:-1:0)';
    for i = 1:n
        idx = padded(i:i+k-1) * powers + 1;
        counts(idx) = counts(idx) + 1;
    end
    probs = counts / n;
    nz = probs(probs > 0);
    val = sum(nz .* log(nz));
end
