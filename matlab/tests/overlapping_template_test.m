% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = overlapping_template_test(bits, m, M, alpha)
    if nargin < 2 || isempty(m), m = 9; end
    if nargin < 3 || isempty(M), M = 1032; end
    if nargin < 4, alpha = 0.01; end
    x = double(bits(:))';
    n = length(x);
    N = floor(n / M);
    if N == 0 || M < m
        p_val = NaN; passed = false; return;
    end

    tmpl = ones(1, m);
    K = 5;
    pi_vals = [0.364091, 0.185659, 0.139381, 0.100571, 0.0704323, 0.139865];
    v = zeros(1, K + 1);

    for i = 1:N
        block = x((i-1)*M + 1 : i*M);
        cnt = 0;
        for j = 1 : M - m + 1
            if isequal(block(j:j+m-1), tmpl)
                cnt = cnt + 1;
            end
        end
        idx = min(cnt, K) + 1;
        v(idx) = v(idx) + 1;
    end

    chi_sq = sum(((v - N * pi_vals).^2) ./ (N * pi_vals));
    p_val = gammainc(chi_sq / 2, K / 2, 'upper');
    passed = p_val >= alpha;
end
