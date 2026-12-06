% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = binary_matrix_rank_test(bits, M, Q, alpha)
    if nargin < 2 || isempty(M), M = 32; end
    if nargin < 3 || isempty(Q), Q = 32; end
    if nargin < 4, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    N = floor(n / (M * Q));
    if N == 0
        p_val = NaN; passed = false; return;
    end

    fm = 0; fm1 = 0; fm_less = 0;
    for i = 1:N
        mat = reshape(x((i-1)*M*Q + 1 : i*M*Q), Q, M)';
        r = gf2_rank(mat);
        if r == M
            fm = fm + 1;
        elseif r == M - 1
            fm1 = fm1 + 1;
        else
            fm_less = fm_less + 1;
        end
    end

    p1 = 0.2888; p2 = 0.5776; p3 = 0.1336;
    chi_sq = ((fm - p1*N)^2)/(p1*N) + ((fm1 - p2*N)^2)/(p2*N) + ((fm_less - p3*N)^2)/(p3*N);
    p_val = exp(-chi_sq / 2);
    passed = p_val >= alpha;
end

function r = gf2_rank(mat)
    [rows, cols] = size(mat);
    r = 0;
    for col = 1:cols
        pivot = find(mat(r+1:rows, col) == 1, 1);
        if isempty(pivot), continue; end
        pivot = pivot + r;
        if pivot ~= r + 1
            mat([r+1, pivot], :) = mat([pivot, r+1], :);
        end
        for row = 1:rows
            if row ~= r + 1 && mat(row, col) == 1
                mat(row, :) = xor(mat(row, :), mat(r+1, :));
            end
        end
        r = r + 1;
        if r == rows, break; end
    end
end
