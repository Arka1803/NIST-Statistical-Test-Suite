% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = serial_test(bits, m, alpha)
    if nargin < 2 || isempty(m), m = 2; end
    if nargin < 3, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    if n == 0 || m < 2 || m >= floor(log2(n))
        p_val = NaN; passed = false; return;
    end

    psi_m = psi_sq(x, m);
    psi_m1 = psi_sq(x, m - 1);
    if m >= 2
        psi_m2 = psi_sq(x, m - 2);
    else
        psi_m2 = 0;
    end

    delta1 = psi_m - psi_m1;
    delta2 = psi_m - 2 * psi_m1 + psi_m2;

    p1 = gammainc(max(delta1, 0) / 2, 2^(m - 2), 'upper');
    if m >= 3
        p2 = gammainc(max(delta2, 0) / 2, 2^(m - 3), 'upper');
    else
        p2 = 1;
    end
    p_val = min(p1, p2);
    passed = p_val >= alpha;
end

function val = psi_sq(x, m)
    if m <= 0
        val = 0; return;
    end
    n = length(x);
    padded = [x, x(1:m-1)];
    counts = zeros(1, 2^m);
    powers = 2.^(m-1:-1:0)';
    for i = 1:n
        idx = padded(i:i+m-1) * powers + 1;
        counts(idx) = counts(idx) + 1;
    end
    val = (2^m / n) * sum(counts.^2) - n;
end
