# Author: Arkaprava Sain, IIT Kharagpur

import math
import numpy as np
from scipy.special import erfc, gammaincc
from .utils import normalize_bits


def dft_spectral_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    if n % 2 == 1:
        x = x[:-1]
        n -= 1
    if n == 0:
        return float("nan"), False
    s = 2 * x.astype(np.float64) - 1.0
    spectrum = np.fft.fft(s)
    mags = np.abs(spectrum[: n // 2])
    t = math.sqrt(math.log(1.0 / 0.05) * n)
    n0 = 0.95 * n / 2.0
    n1 = float(np.sum(mags < t))
    d = (n1 - n0) / math.sqrt(n * 0.95 * 0.05 / 4.0)
    p_value = float(erfc(abs(d) / math.sqrt(2.0)))
    return p_value, p_value >= alpha


def non_overlapping_template_test(bits, template="000000001", N=8, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    m = len(template)
    M = n // N
    if M < m or N == 0:
        return float("nan"), False

    tmpl = np.array([int(c) for c in template], dtype=np.int8)
    w = np.zeros(N, dtype=np.int64)
    for i in range(N):
        block = x[i * M : (i + 1) * M]
        j = 0
        while j <= M - m:
            if np.array_equal(block[j : j + m], tmpl):
                w[i] += 1
                j += m
            else:
                j += 1

    mu = (M - m + 1) / (2.0 ** m)
    var = M * (1.0 / (2.0 ** m) - (2.0 * m - 1.0) / (2.0 ** (2 * m)))
    if var <= 0:
        return float("nan"), False
    chi_sq = float(np.sum(((w - mu) ** 2) / var))
    p_value = float(gammaincc(N / 2.0, chi_sq / 2.0))
    return p_value, p_value >= alpha


def overlapping_template_test(bits, m=9, M=1032, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    N = n // M
    if N == 0 or M < m:
        return float("nan"), False

    tmpl = np.ones(m, dtype=np.int8)
    K = 5
    pi_vals = [0.364091, 0.185659, 0.139381, 0.100571, 0.0704323, 0.139865]
    v = np.zeros(K + 1, dtype=np.int64)

    for i in range(N):
        block = x[i * M : (i + 1) * M]
        count = 0
        for j in range(M - m + 1):
            if np.array_equal(block[j : j + m], tmpl):
                count += 1
        v[min(count, K)] += 1

    pi_arr = np.array(pi_vals)
    chi_sq = float(np.sum(((v - N * pi_arr) ** 2) / (N * pi_arr)))
    p_value = float(gammaincc(K / 2.0, chi_sq / 2.0))
    return p_value, p_value >= alpha


def maurers_universal_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    params = [
        (387840, 6, 5.2177052, 2.954),
        (904960, 7, 6.1962507, 3.125),
        (2068480, 8, 7.1836656, 3.238),
        (4654080, 9, 8.1764248, 3.311),
        (10342400, 10, 9.1723243, 3.356),
        (22753280, 11, 10.170032, 3.384),
        (49643520, 12, 11.168765, 3.401),
        (107560960, 13, 12.168070, 3.410),
        (231669760, 14, 13.167693, 3.416),
        (496435200, 15, 14.167488, 3.419),
        (1059061760, 16, 15.167379, 3.421),
    ]
    L, expected_val, variance = None, None, None
    for min_n, l_val, ev, var in reversed(params):
        if n >= min_n:
            L, expected_val, variance = l_val, ev, var
            break
    if L is None:
        return float("nan"), False

    Q = 10 * (2 ** L)
    K = (n // L) - Q
    if K <= 0:
        return float("nan"), False

    table = np.zeros(2 ** L, dtype=np.int64)
    blocks = x[: (Q + K) * L].reshape(Q + K, L)
    powers = 2 ** np.arange(L - 1, -1, -1, dtype=np.int64)
    vals = blocks @ powers

    for i in range(Q):
        table[vals[i]] = i + 1

    total = 0.0
    for i in range(Q, Q + K):
        v = vals[i]
        total += math.log2((i + 1) - table[v])
        table[v] = i + 1

    fn = total / K
    c = 0.7 - 0.8 / L + (4.0 + 32.0 / L) * (K ** (-3.0 / L)) / 15.0
    sigma = c * math.sqrt(variance / K)
    p_value = float(erfc(abs((fn - expected_val) / (math.sqrt(2.0) * sigma))))
    return p_value, p_value >= alpha


def _berlekamp_massey(seq):
    n = len(seq)
    c = np.zeros(n, dtype=np.int8)
    b = np.zeros(n, dtype=np.int8)
    c[0] = 1
    b[0] = 1
    L = 0
    m = -1
    for N in range(n):
        d = int(seq[N])
        for i in range(1, L + 1):
            d ^= int(c[i] & seq[N - i])
        if d == 1:
            t = c.copy()
            shift = N - m
            if shift < n:
                c[shift:] ^= b[: n - shift]
            if L <= N // 2:
                L = N + 1 - L
                m = N
                b = t
    return L


def linear_complexity_test(bits, M=500, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    N = n // M
    if N == 0 or M < 2:
        return float("nan"), False

    K = 6
    pi_vals = [0.010417, 0.03125, 0.125, 0.5, 0.25, 0.0625, 0.020833]
    mu = M / 2.0 + (9.0 + ((-1) ** (M + 1))) / 36.0 - (M / 3.0 + 2.0 / 9.0) / (2.0 ** M)
    sign = (-1) ** M
    v = np.zeros(K + 1, dtype=np.int64)

    for i in range(N):
        L = _berlekamp_massey(x[i * M : (i + 1) * M])
        T = sign * (L - mu) + 2.0 / 9.0
        if T <= -2.5:
            v[0] += 1
        elif T <= -1.5:
            v[1] += 1
        elif T <= -0.5:
            v[2] += 1
        elif T <= 0.5:
            v[3] += 1
        elif T <= 1.5:
            v[4] += 1
        elif T <= 2.5:
            v[5] += 1
        else:
            v[6] += 1

    pi_arr = np.array(pi_vals)
    chi_sq = float(np.sum(((v - N * pi_arr) ** 2) / (N * pi_arr)))
    p_value = float(gammaincc(K / 2.0, chi_sq / 2.0))
    return p_value, p_value >= alpha
