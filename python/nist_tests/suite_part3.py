# Author: Arkaprava Sain, IIT Kharagpur

import math
import numpy as np
from scipy.special import erfc, gammaincc
from scipy.stats import norm
from .utils import normalize_bits


def _psi_sq(x, m):
    if m <= 0:
        return 0.0
    n = len(x)
    padded = np.concatenate([x, x[: m - 1]])
    counts = np.zeros(2 ** m, dtype=np.int64)
    powers = 2 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    for i in range(n):
        idx = int(padded[i : i + m] @ powers)
        counts[idx] += 1
    return (2.0 ** m / n) * float(np.sum(counts ** 2)) - n


def serial_test(bits, m=2, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    if n == 0 or m < 2 or m >= int(math.log2(n)):
        return float("nan"), False

    psi_m = _psi_sq(x, m)
    psi_m1 = _psi_sq(x, m - 1)
    psi_m2 = _psi_sq(x, m - 2) if m >= 2 else 0.0

    delta1 = psi_m - psi_m1
    delta2 = psi_m - 2.0 * psi_m1 + psi_m2

    p1 = float(gammaincc(2 ** (m - 2), max(delta1, 0.0) / 2.0))
    p2 = float(gammaincc(2 ** (m - 3), max(delta2, 0.0) / 2.0)) if m >= 3 else 1.0
    p_value = min(p1, p2)
    return p_value, p_value >= alpha


def approximate_entropy_test(bits, m=2, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    if n == 0 or m < 1:
        return float("nan"), False

    def _phi(k):
        padded = np.concatenate([x, x[: k - 1]])
        counts = np.zeros(2 ** k, dtype=np.int64)
        powers = 2 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        for i in range(n):
            idx = int(padded[i : i + k] @ powers)
            counts[idx] += 1
        probs = counts / float(n)
        nonzero = probs[probs > 0]
        return float(np.sum(nonzero * np.log(nonzero)))

    apen = _phi(m) - _phi(m + 1)
    chi_sq = 2.0 * n * (math.log(2.0) - apen)
    p_value = float(gammaincc(2 ** (m - 1), max(chi_sq, 0.0) / 2.0))
    return p_value, p_value >= alpha


def cumulative_sums_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    s_vals = 2 * x.astype(np.int64) - 1

    def _cusum_p(seq):
        z = float(np.max(np.abs(np.cumsum(seq))))
        if z == 0.0:
            return 1.0
        sqrt_n = math.sqrt(n)
        start1 = int(math.floor((-n / z + 1.0) / 4.0))
        end1 = int(math.floor((n / z - 1.0) / 4.0))
        sum1 = 0.0
        for k in range(start1, end1 + 1):
            sum1 += norm.cdf((4 * k + 1) * z / sqrt_n) - norm.cdf((4 * k - 1) * z / sqrt_n)

        start2 = int(math.floor((-n / z - 3.0) / 4.0))
        end2 = int(math.floor((n / z - 1.0) / 4.0))
        sum2 = 0.0
        for k in range(start2, end2 + 1):
            sum2 += norm.cdf((4 * k + 3) * z / sqrt_n) - norm.cdf((4 * k + 1) * z / sqrt_n)

        return float(1.0 - sum1 + sum2)

    p_fwd = _cusum_p(s_vals)
    p_bwd = _cusum_p(s_vals[::-1])
    p_value = min(p_fwd, p_bwd)
    return p_value, p_value >= alpha


def random_excursions_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    s = np.concatenate([[0], np.cumsum(2 * x.astype(np.int64) - 1), [0]])
    zero_idx = np.where(s == 0)[0]
    J = len(zero_idx) - 1
    if J < 500:
        return float("nan"), False

    states = [-4, -3, -2, -1, 1, 2, 3, 4]
    pi_table = {
        1: [0.5000, 0.2500, 0.1250, 0.0625, 0.0312, 0.0312],
        2: [0.7500, 0.0625, 0.0469, 0.0352, 0.0264, 0.0791],
        3: [0.8333, 0.0278, 0.0231, 0.0193, 0.0161, 0.0804],
        4: [0.8750, 0.0156, 0.0137, 0.0120, 0.0105, 0.0733],
    }

    p_values = []
    for state in states:
        v = np.zeros(6, dtype=np.int64)
        for j in range(J):
            cycle = s[zero_idx[j] : zero_idx[j + 1] + 1]
            cnt = int(np.sum(cycle == state))
            v[min(cnt, 5)] += 1
        pi_arr = np.array(pi_table[abs(state)])
        chi_sq = float(np.sum(((v - J * pi_arr) ** 2) / (J * pi_arr)))
        p_values.append(float(gammaincc(2.5, chi_sq / 2.0)))

    p_value = min(p_values)
    return p_value, p_value >= alpha


def random_excursions_variant_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    s = np.concatenate([[0], np.cumsum(2 * x.astype(np.int64) - 1), [0]])
    J = int(np.sum(s == 0)) - 1
    if J < 500:
        return float("nan"), False

    states = [-9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    p_values = []
    for state in states:
        cnt = int(np.sum(s[1:-1] == state))
        num = abs(cnt - J)
        den = math.sqrt(2.0 * J * (4.0 * abs(state) - 2.0))
        p_values.append(float(erfc(num / den)))

    p_value = min(p_values)
    return p_value, p_value >= alpha
