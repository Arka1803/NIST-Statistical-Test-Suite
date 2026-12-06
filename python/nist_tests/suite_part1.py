# Author: Arkaprava Sain, IIT Kharagpur

import math
import numpy as np
from scipy.special import erfc, gammaincc
from .utils import normalize_bits


def frequency_monobit_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    s = np.sum(2 * x - 1)
    s_obs = abs(s) / math.sqrt(n)
    p_value = float(erfc(s_obs / math.sqrt(2.0)))
    return p_value, p_value >= alpha


def block_frequency_test(bits, M=128, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    N = n // M
    if N == 0:
        return float("nan"), False
    blocks = x[: N * M].reshape(N, M)
    pi = np.mean(blocks, axis=1)
    chi_sq = 4.0 * M * np.sum((pi - 0.5) ** 2)
    p_value = float(gammaincc(N / 2.0, chi_sq / 2.0))
    return p_value, p_value >= alpha


def runs_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    pi = float(np.mean(x))
    tau = 2.0 / math.sqrt(n)
    if abs(pi - 0.5) >= tau:
        return 0.0, False
    v_obs = 1 + int(np.sum(x[:-1] != x[1:]))
    num = abs(v_obs - 2.0 * n * pi * (1.0 - pi))
    den = 2.0 * math.sqrt(2.0 * n) * pi * (1.0 - pi)
    p_value = float(erfc(num / den))
    return p_value, p_value >= alpha


def longest_run_ones_test(bits, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    if n < 128:
        return float("nan"), False
    if n < 6272:
        M, K, N = 8, 3, 16
        v_edges = [1, 2, 3, 4]
        pi_vals = [0.2148, 0.3672, 0.2305, 0.1875]
    elif n < 750000:
        M, K, N = 128, 5, 49
        v_edges = [4, 5, 6, 7, 8, 9]
        pi_vals = [0.1174, 0.2430, 0.2493, 0.1752, 0.1027, 0.1124]
    else:
        M, K, N = 10000, 6, 75
        v_edges = [10, 11, 12, 13, 14, 15, 16]
        pi_vals = [0.0882, 0.2092, 0.2483, 0.1933, 0.1208, 0.0675, 0.0727]

    num_blocks = min(N, n // M)
    if num_blocks == 0:
        return float("nan"), False

    v = np.zeros(K + 1, dtype=np.int64)
    for i in range(num_blocks):
        block = x[i * M : (i + 1) * M]
        max_run = 0
        cur_run = 0
        for b in block:
            if b == 1:
                cur_run += 1
                if cur_run > max_run:
                    max_run = cur_run
            else:
                cur_run = 0
        if max_run <= v_edges[0]:
            v[0] += 1
        elif max_run >= v_edges[-1]:
            v[-1] += 1
        else:
            for j in range(1, K):
                if max_run == v_edges[j]:
                    v[j] += 1
                    break

    pi_arr = np.array(pi_vals)
    chi_sq = float(np.sum(((v - num_blocks * pi_arr) ** 2) / (num_blocks * pi_arr)))
    p_value = float(gammaincc(K / 2.0, chi_sq / 2.0))
    return p_value, p_value >= alpha


def _gf2_rank(mat):
    m = mat.copy()
    rows, cols = m.shape
    rank = 0
    for col in range(cols):
        pivot = -1
        for r in range(rank, rows):
            if m[r, col] == 1:
                pivot = r
                break
        if pivot == -1:
            continue
        if pivot != rank:
            m[[rank, pivot]] = m[[pivot, rank]]
        for r in range(rows):
            if r != rank and m[r, col] == 1:
                m[r] ^= m[rank]
        rank += 1
        if rank == rows:
            break
    return rank


def binary_matrix_rank_test(bits, M=32, Q=32, alpha=0.01):
    x = normalize_bits(bits)
    n = len(x)
    N = n // (M * Q)
    if N == 0:
        return float("nan"), False

    fm = fm_1 = fm_less = 0
    for i in range(N):
        mat = x[i * M * Q : (i + 1) * M * Q].reshape(M, Q)
        r = _gf2_rank(mat)
        if r == M:
            fm += 1
        elif r == M - 1:
            fm_1 += 1
        else:
            fm_less += 1

    p1 = 0.2888
    p2 = 0.5776
    p3 = 0.1336
    chi_sq = (
        ((fm - p1 * N) ** 2) / (p1 * N)
        + ((fm_1 - p2 * N) ** 2) / (p2 * N)
        + ((fm_less - p3 * N) ** 2) / (p3 * N)
    )
    p_value = float(math.exp(-chi_sq / 2.0))
    return p_value, p_value >= alpha
