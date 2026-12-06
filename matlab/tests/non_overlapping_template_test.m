% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = non_overlapping_template_test(bits, template, N, alpha)
    if nargin < 2 || isempty(template), template = [0 0 0 0 0 0 0 0 1]; end
    if nargin < 3 || isempty(N), N = 8; end
    if nargin < 4, alpha = 0.01; end
    if ischar(template) || isstring(template)
        template = double(char(template)) - '0';
    end
    x = double(bits(:))';
    n = length(x);
    m = length(template);
    M = floor(n / N);
    if M < m || N == 0
        p_val = NaN; passed = false; return;
    end

    w = zeros(1, N);
    for i = 1:N
        block = x((i-1)*M + 1 : i*M);
        j = 1;
        while j <= M - m + 1
            if isequal(block(j:j+m-1), template)
                w(i) = w(i) + 1;
                j = j + m;
            else
                j = j + 1;
            end
        end
    end

    mu = (M - m + 1) / (2^m);
    var_val = M * (1/(2^m) - (2*m - 1)/(2^(2*m)));
    if var_val <= 0
        p_val = NaN; passed = false; return;
    end
    chi_sq = sum(((w - mu).^2) / var_val);
    p_val = gammainc(chi_sq / 2, N / 2, 'upper');
    passed = p_val >= alpha;
end
