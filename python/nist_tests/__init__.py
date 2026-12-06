# Author: Arkaprava Sain, IIT Kharagpur

from .suite_part1 import (
    frequency_monobit_test,
    block_frequency_test,
    runs_test,
    longest_run_ones_test,
    binary_matrix_rank_test,
)
from .suite_part2 import (
    dft_spectral_test,
    non_overlapping_template_test,
    overlapping_template_test,
    maurers_universal_test,
    linear_complexity_test,
)
from .suite_part3 import (
    serial_test,
    approximate_entropy_test,
    cumulative_sums_test,
    random_excursions_test,
    random_excursions_variant_test,
)
from .utils import load_bits_from_xlsx, load_bits_from_txt, normalize_bits

ALL_TESTS = [
    ("01. Frequency (Monobit)", frequency_monobit_test),
    ("02. Block Frequency", block_frequency_test),
    ("03. Runs", runs_test),
    ("04. Longest Run of Ones", longest_run_ones_test),
    ("05. Binary Matrix Rank", binary_matrix_rank_test),
    ("06. DFT (Spectral)", dft_spectral_test),
    ("07. Non-overlapping Template", non_overlapping_template_test),
    ("08. Overlapping Template", overlapping_template_test),
    ("09. Maurer's Universal", maurers_universal_test),
    ("10. Linear Complexity", linear_complexity_test),
    ("11. Serial", serial_test),
    ("12. Approximate Entropy", approximate_entropy_test),
    ("13. Cumulative Sums", cumulative_sums_test),
    ("14. Random Excursions", random_excursions_test),
    ("15. Random Excursions Variant", random_excursions_variant_test),
]
