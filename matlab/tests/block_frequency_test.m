% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = block_frequency_test(bits, M, alpha)
    if nargin < 2 || isempty(M), M = 128; end
    if nargin < 3, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    N = floor(n / M);
    if N == 0
        p_val = NaN;
        passed = false;
        return;
    end
    blocks = reshape(x(1:N*M), M, N);
    pi_vals = mean(blocks, 1);
    chi_sq = 4 * M * sum((pi_vals - 0.5).^2);
    p_val = gammainc(chi_sq / 2, N / 2, 'upper');
    passed = p_val >= alpha;
end
