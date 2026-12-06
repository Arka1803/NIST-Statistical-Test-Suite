% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = maurers_universal_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    params = [
        387840,     6,  5.2177052, 2.954;
        904960,     7,  6.1962507, 3.125;
        2068480,    8,  7.1836656, 3.238;
        4654080,    9,  8.1764248, 3.311;
        10342400,  10,  9.1723243, 3.356;
        22753280,  11, 10.170032,  3.384;
        49643520,  12, 11.168765,  3.401;
        107560960, 13, 12.168070,  3.410;
        231669760, 14, 13.167693,  3.416;
        496435200, 15, 14.167488,  3.419;
        1059061760,16, 15.167379,  3.421
    ];

    L = NaN; expected_val = NaN; variance = NaN;
    for r = size(params, 1):-1:1
        if n >= params(r, 1)
            L = params(r, 2);
            expected_val = params(r, 3);
            variance = params(r, 4);
            break;
        end
    end
    if isnan(L)
        p_val = NaN; passed = false; return;
    end

    Q = 10 * (2^L);
    K = floor(n / L) - Q;
    if K <= 0
        p_val = NaN; passed = false; return;
    end

    table = zeros(1, 2^L);
    blocks = reshape(x(1:(Q+K)*L), L, Q+K)';
    powers = 2.^(L-1:-1:0)';
    vals = blocks * powers + 1;

    for i = 1:Q
        table(vals(i)) = i;
    end

    total = 0;
    for i = Q+1 : Q+K
        v = vals(i);
        total = total + log2(i - table(v));
        table(v) = i;
    end

    fn = total / K;
    c = 0.7 - 0.8/L + (4 + 32/L) * (K^(-3/L)) / 15;
    sigma = c * sqrt(variance / K);
    p_val = erfc(abs((fn - expected_val) / (sqrt(2) * sigma)));
    passed = p_val >= alpha;
end
