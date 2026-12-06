% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = random_excursions_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:))';
    s = [0, cumsum(2 * x - 1), 0];
    zero_idx = find(s == 0);
    J = length(zero_idx) - 1;
    if J < 500
        p_val = NaN; passed = false; return;
    end

    states = [-4, -3, -2, -1, 1, 2, 3, 4];
    pi_table = [
        0.5000, 0.2500, 0.1250, 0.0625, 0.0312, 0.0312;
        0.7500, 0.0625, 0.0469, 0.0352, 0.0264, 0.0791;
        0.8333, 0.0278, 0.0231, 0.0193, 0.0161, 0.0804;
        0.8750, 0.0156, 0.0137, 0.0120, 0.0105, 0.0733
    ];

    p_vals = zeros(1, length(states));
    for idx = 1:length(states)
        st = states(idx);
        v = zeros(1, 6);
        for j = 1:J
            cycle = s(zero_idx(j) : zero_idx(j+1));
            cnt = sum(cycle == st);
            v(min(cnt, 5) + 1) = v(min(cnt, 5) + 1) + 1;
        end
        pi_arr = pi_table(abs(st), :);
        chi_sq = sum(((v - J * pi_arr).^2) ./ (J * pi_arr));
        p_vals(idx) = gammainc(chi_sq / 2, 2.5, 'upper');
    end

    p_val = min(p_vals);
    passed = p_val >= alpha;
end
