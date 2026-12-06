% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = random_excursions_variant_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:))';
    s = [0, cumsum(2 * x - 1), 0];
    J = sum(s == 0) - 1;
    if J < 500
        p_val = NaN; passed = false; return;
    end

    states = [-9:-1, 1:9];
    p_vals = zeros(1, length(states));
    for idx = 1:length(states)
        st = states(idx);
        cnt = sum(s(2:end-1) == st);
        num = abs(cnt - J);
        den = sqrt(2 * J * (4 * abs(st) - 2));
        p_vals(idx) = erfc(num / den);
    end

    p_val = min(p_vals);
    passed = p_val >= alpha;
end
