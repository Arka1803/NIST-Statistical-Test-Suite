% Author: Arkaprava Sain, IIT Kharagpur

function [p_val, passed] = dft_spectral_test(bits, alpha)
    if nargin < 2, alpha = 0.01; end
    x = double(bits(:));
    n = length(x);
    if mod(n, 2) == 1
        x = x(1:end-1);
        n = n - 1;
    end
    if n == 0
        p_val = NaN; passed = false; return;
    end
    s = 2 * x - 1;
    spectrum = fft(s);
    mags = abs(spectrum(1 : n/2));
    t = sqrt(log(1 / 0.05) * n);
    n0 = 0.95 * n / 2;
    n1 = sum(mags < t);
    d = (n1 - n0) / sqrt(n * 0.95 * 0.05 / 4);
    p_val = erfc(abs(d) / sqrt(2));
    passed = p_val >= alpha;
end
