% Author: Arkaprava Sain, IIT Kharagpur

function results = run_nist_suite(bits, alpha)
    if nargin < 2 || isempty(alpha), alpha = 0.01; end

    this_dir = fileparts(mfilename('fullpath'));
    addpath(fullfile(this_dir, 'tests'));

    if nargin < 1 || isempty(bits)
        xlsx_path = fullfile(this_dir, '..', 'VOLTAGE_LEV_VALS.xlsx');
        data = readmatrix(xlsx_path);
        col = data(:, 5);
        bits = col(col == 0 | col == 1);
    end

    bits = double(bits(:));
    n_bits = length(bits);

    tests = {
        '01. Frequency (Monobit)',        @(b, a) frequency_monobit_test(b, a);
        '02. Block Frequency',            @(b, a) block_frequency_test(b, 128, a);
        '03. Runs',                       @(b, a) runs_test(b, a);
        '04. Longest Run of Ones',        @(b, a) longest_run_ones_test(b, a);
        '05. Binary Matrix Rank',         @(b, a) binary_matrix_rank_test(b, 32, 32, a);
        '06. DFT (Spectral)',             @(b, a) dft_spectral_test(b, a);
        '07. Non-overlapping Template',   @(b, a) non_overlapping_template_test(b, '000000001', 8, a);
        '08. Overlapping Template',       @(b, a) overlapping_template_test(b, 9, 1032, a);
        '09. Maurer''s Universal',        @(b, a) maurers_universal_test(b, a);
        '10. Linear Complexity',          @(b, a) linear_complexity_test(b, 500, a);
        '11. Serial',                     @(b, a) serial_test(b, 2, a);
        '12. Approximate Entropy',        @(b, a) approximate_entropy_test(b, 2, a);
        '13. Cumulative Sums',            @(b, a) cumulative_sums_test(b, a);
        '14. Random Excursions',          @(b, a) random_excursions_test(b, a);
        '15. Random Excursions Variant',  @(b, a) random_excursions_variant_test(b, a)
    };

    num_tests = size(tests, 1);
    results = struct('name', {}, 'p_value', {}, 'passed', {});

    fprintf('%s\n', repmat('=', 1, 62));
    fprintf('NIST SP 800-22 Statistical Test Suite (n = %d, alpha = %.2f)\n', n_bits, alpha);
    fprintf('%s\n', repmat('=', 1, 62));
    fprintf('%-34s %12s %12s\n', 'Test Name', 'P-value', 'Result');
    fprintf('%s\n', repmat('-', 1, 62));

    passed_count = 0;
    applicable_count = 0;

    for i = 1:num_tests
        name = tests{i, 1};
        fn = tests{i, 2};
        [p_val, passed] = fn(bits, alpha);
        results(i).name = name;
        results(i).p_value = p_val;
        results(i).passed = passed;

        if isnan(p_val)
            p_str = 'N/A';
            res_str = 'N/A';
        else
            applicable_count = applicable_count + 1;
            p_str = sprintf('%.6f', p_val);
            if passed
                res_str = 'PASS';
                passed_count = passed_count + 1;
            else
                res_str = 'FAIL';
            end
        end
        fprintf('%-34s %12s %12s\n', name, p_str, res_str);
    end

    fprintf('%s\n', repmat('-', 1, 62));
    fprintf('Summary: %d/%d applicable tests passed (total %d).\n', passed_count, applicable_count, num_tests);
    fprintf('%s\n', repmat('=', 1, 62));
end
