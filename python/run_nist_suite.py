# Author: Arkaprava Sain, IIT Kharagpur

import argparse
import math
import os
import sys
import numpy as np

from nist_tests import ALL_TESTS, load_bits_from_txt, load_bits_from_xlsx


def run_suite(bits, alpha=0.01):
    results = []
    for name, fn in ALL_TESTS:
        p_val, passed = fn(bits, alpha=alpha)
        results.append((name, p_val, passed))
    return results


def print_results(results, n_bits, alpha):
    width = 62
    print("=" * width)
    print(f"NIST SP 800-22 Statistical Test Suite (n = {n_bits}, alpha = {alpha})")
    print("=" * width)
    print(f"{'Test Name':<34} {'P-value':>12} {'Result':>12}")
    print("-" * width)

    passed_count = 0
    applicable_count = 0
    for name, p_val, passed in results:
        if math.isnan(p_val):
            p_str = "N/A"
            res_str = "N/A"
        else:
            applicable_count += 1
            p_str = f"{p_val:.6f}"
            res_str = "PASS" if passed else "FAIL"
            if passed:
                passed_count += 1
        print(f"{name:<34} {p_str:>12} {res_str:>12}")

    print("-" * width)
    print(f"Summary: {passed_count}/{applicable_count} applicable tests passed (total {len(results)}).")
    print("=" * width)


def main():
    parser = argparse.ArgumentParser(description="Run NIST SP 800-22 Statistical Test Suite.")
    parser.add_argument(
        "--input",
        default=os.path.join(os.path.dirname(__file__), "..", "VOLTAGE_LEV_VALS.xlsx"),
        help="Path to .xlsx or .txt file containing binary sequence.",
    )
    parser.add_argument("--col", type=int, default=4, help="0-based column index for .xlsx input.")
    parser.add_argument("--alpha", type=float, default=0.01, help="Significance level (default: 0.01).")
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run suite on a 1,000,000-bit pseudo-random sequence to verify all 15 tests.",
    )
    args = parser.parse_args()

    if args.self_test:
        rng = np.random.default_rng(42)
        bits = rng.integers(0, 2, size=1_000_000, dtype=np.int8)
    elif args.input.lower().endswith(".xlsx"):
        bits = load_bits_from_xlsx(args.input, column_index=args.col)
    else:
        bits = load_bits_from_txt(args.input)

    results = run_suite(bits, alpha=args.alpha)
    print_results(results, len(bits), args.alpha)
    sys.exit(0)


if __name__ == "__main__":
    main()
