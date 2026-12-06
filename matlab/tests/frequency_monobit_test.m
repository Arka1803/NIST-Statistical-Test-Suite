% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = frequency_monobit_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    s = sum(2 * x - 1);
    s_obs = abs(s) / sqrt(n);
    p_val = erfc(s_obs / sqrt(2));
    passed = p_val >= alpha;
end
