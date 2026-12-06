% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = runs_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    pi_val = mean(x);
    tau = 2 / sqrt(n);
    if abs(pi_val - 0.5) >= tau
        p_val = 0;
        passed = false;
        return;
    end
    v_obs = 1 + sum(x(1:end-1) ~= x(2:end));
    num = abs(v_obs - 2 * n * pi_val * (1 - pi_val));
    den = 2 * sqrt(2 * n) * pi_val * (1 - pi_val);
    p_val = erfc(num / den);
    passed = p_val >= alpha;
end
