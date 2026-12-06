% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = linear_complexity_test(bits, M, alpha)
    if nargin < 2 || isempty(M), M = 500; end
    if nargin < 3, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    N = floor(n / M);
    if N == 0 || M < 2
        p_val = NaN; passed = false; return;
    end

    K = 6;
    pi_vals = [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833];
    mu = M/2 + (9 + (-1)^(M+1))/36 - (M/3 + 2/9)/(2^M);
    sgn = (-1)^M;
    v = zeros(1, K + 1);

    for i = 1:N
        L = berlekamp_massey(x((i-1)*M + 1 : i*M));
        T = sgn * (L - mu) + 2/9;
        if T <= -2.5, v(1) = v(1) + 1;
        elseif T <= -1.5, v(2) = v(2) + 1;
        elseif T <= -0.5, v(3) = v(3) + 1;
        elseif T <= 0.5, v(4) = v(4) + 1;
        elseif T <= 1.5, v(5) = v(5) + 1;
        elseif T <= 2.5, v(6) = v(6) + 1;
        else, v(7) = v(7) + 1;
        end
    end

    chi_sq = sum(((v - N * pi_vals).^2) ./ (N * pi_vals));
    p_val = gammainc(chi_sq / 2, K / 2, 'upper');
    passed = p_val >= alpha;
end

function L = berlekamp_massey(seq)
    n = length(seq);
    c = zeros(1, n); b = zeros(1, n);
    c(1) = 1; b(1) = 1;
    L = 0; m = -1;
    for N = 0:n-1
        d = seq(N + 1);
        for i = 1:L
            d = xor(d, c(i + 1) & seq(N - i + 1));
        end
        if d == 1
            t = c;
            shift = N - m;
            if shift < n
                c(shift+1:n) = xor(c(shift+1:n), b(1:n-shift));
            end
            if L <= floor(N / 2)
                L = N + 1 - L;
                m = N;
                b = t;
            end
        end
    end
end
