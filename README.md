# NIST SP 800-22 Statistical Test Suite (MATLAB & Python)

Complete, formalized implementation of all **15 NIST SP 800-22 Rev. 1a** statistical tests for randomness, with automated test runners in both **Python** and **MATLAB**.

## Directory Structure

```text
.
├── VOLTAGE_LEV_VALS.xlsx          # Sample binary dataset
├── README.md
├── python/
│   ├── run_nist_suite.py          # Automated Python test runner
│   └── nist_tests/                # 15 NIST test implementations
│       ├── __init__.py
│       ├── utils.py
│       ├── suite_part1.py         # Tests 01–05
│       ├── suite_part2.py         # Tests 06–10
│       └── suite_part3.py         # Tests 11–15
└── matlab/
    ├── run_nist_suite.m           # Automated MATLAB test runner
    └── tests/                     # 15 NIST test functions (.m)
```

## Implemented Tests (15 / 15)

| # | Test Name | Default Parameters |
|---|-----------|--------------------|
| 01 | Frequency (Monobit) Test | — |
| 02 | Frequency Test within a Block | `M = 128` |
| 03 | Runs Test | — |
| 04 | Longest Run of Ones in a Block | Adaptive `M` (`8`, `128`, `10000`) |
| 05 | Binary Matrix Rank Test | `M = 32, Q = 32` |
| 06 | Discrete Fourier Transform (Spectral) Test | — |
| 07 | Non-overlapping Template Matching Test | `template = "000000001", N = 8` |
| 08 | Overlapping Template Matching Test | `m = 9, M = 1032` |
| 09 | Maurer's "Universal Statistical" Test | Adaptive `L` (`6..16`), requires `n >= 387840` |
| 10 | Linear Complexity Test | `M = 500` |
| 11 | Serial Test | `m = 2` |
| 12 | Approximate Entropy Test | `m = 2` |
| 13 | Cumulative Sums (Cusum) Test | Forward & Backward |
| 14 | Random Excursions Test | Requires `J >= 500` cycles |
| 15 | Random Excursions Variant Test | Requires `J >= 500` cycles |

## Usage

### Python

Requirements: `numpy`, `scipy` (built-in `zipfile` + `xml` handles `.xlsx` without extra packages).

Run on the default dataset (`VOLTAGE_LEV_VALS.xlsx`):
```bash
python python/run_nist_suite.py
```

Run on a custom `.txt` or `.xlsx` file:
```bash
python python/run_nist_suite.py --input path/to/bits.txt --alpha 0.01
```

Run the 1,000,000-bit PRNG self-test (verifies all 15 tests):
```bash
python python/run_nist_suite.py --self-test
```

### MATLAB

Run on the default dataset (`VOLTAGE_LEV_VALS.xlsx`):
```matlab
cd matlab
run_nist_suite
```

Run on a custom binary vector `bits` with significance level `alpha`:
```matlab
results = run_nist_suite(bits, 0.01);
```

## Output Format

Both runners output a formatted summary table:

```text
==============================================================
NIST SP 800-22 Statistical Test Suite (n = 1000000, alpha = 0.01)
==============================================================
Test Name                               P-value       Result
--------------------------------------------------------------
01. Frequency (Monobit)                0.854013         PASS
...
15. Random Excursions Variant          0.084663         PASS
--------------------------------------------------------------
Summary: 15/15 applicable tests passed (total 15).
==============================================================
```

A test **PASSES** if `P-value >= alpha` (default `alpha = 0.01`). Tests whose minimum sequence-length or cycle-count requirements are not met report `N/A`.

---

**Author:** Arkaprava Sain, IIT Kharagpur
