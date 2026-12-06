% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = longest_run_ones_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    if n < 128
        p_val = NaN; passed = false; return;
    elseif n < 6272
        M = 8; K = 3; N = 16;
        v_edges = [1, 2, 3, 4];
        pi_vals = [0.2148, 0.3672, 0.2305, 0.1875];
    elseif n < 750000
        M = 128; K = 5; N = 49;
        v_edges = [4, 5, 6, 7, 8, 9];
        pi_vals = [0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124];
    else
        M = 10000; K = 6; N = 75;
        v_edges = [10, 11, 12, 13, 14, 15, 16];
        pi_vals = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727];
    end

    num_blocks = min(N, floor(n / M));
    if num_blocks == 0
        p_val = NaN; passed = false; return;
    end

    v = zeros(1, K + 1);
    for i = 1:num_blocks
        block = x((i-1)*M + 1 : i*M);
        max_run = 0; cur_run = 0;
        for b = block'
            if b == 1
                cur_run = cur_run + 1;
                if cur_run > max_run, max_run = cur_run; end
            else
                cur_run = 0;
            end
        end
        if max_run <= v_edges(1)
            v(1) = v(1) + 1;
        elseif max_run >= v_edges(end)
            v(end) = v(end) + 1;
        else
            idx = find(v_edges == max_run, 1);
            v(idx) = v(idx) + 1;
        end
    end

    chi_sq = sum(((v - num_blocks * pi_vals).^2) ./ (num_blocks * pi_vals));
    p_val = gammainc(chi_sq / 2, K / 2, 'upper');
    passed = p_val >= alpha;
end
