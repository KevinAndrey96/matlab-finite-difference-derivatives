function tests = test_finite_difference()
    tests = {@recovers_the_original_fourth_derivative, @is_exact_for_low_degree_polynomials, ...
             @shows_the_expected_truncation_order, @one_sided_schemes_work_at_boundaries, ...
             @higher_accuracy_improves_the_estimate, @returns_the_step_used, ...
             @step_study_shows_round_off_for_tiny_steps, @validates_input};
end

function recovers_the_original_fourth_derivative()
    f = @(x) x.^5.7;
    exact = 5.7 * 4.7 * 3.7 * 2.7 * 24^1.7;
    value = finite_difference(f, 24, 4);
    assert_close(value, exact, 1e-5 * exact, 'fourth derivative of x^5.7 at 24');
end

function is_exact_for_low_degree_polynomials()
    p = @(x) 2 * x.^3 - x.^2 + 5;
    options = struct('step', 0.5);
    five_point = struct('step', 0.5, 'accuracy', 4);
    assert_close(finite_difference(p, 1.5, 1, five_point), 6 * 1.5^2 - 3, 1e-12, 'first');
    assert_close(finite_difference(p, 1.5, 2, options), 12 * 1.5 - 2, 1e-12, 'second');
    assert_close(finite_difference(p, 1.5, 3, options), 12, 1e-12, 'third');
end

function shows_the_expected_truncation_order()
    study = step_study(@exp, 0, 1, 1, [0.1, 0.05]);
    ratio = study(1).absolute_error / study(2).absolute_error;
    assert_true(abs(ratio - 4) < 0.05, ...
                sprintf('halving h divides the error by 4, got %.3f', ratio));
end

function one_sided_schemes_work_at_boundaries()
    forward = finite_difference(@sqrt, 1, 1, struct('scheme', 'forward'));
    backward = finite_difference(@sqrt, 1, 1, struct('scheme', 'backward'));
    assert_close(forward, 0.5, 1e-7, 'forward');
    assert_close(backward, 0.5, 1e-7, 'backward');
end

function higher_accuracy_improves_the_estimate()
    exact = cos(1);
    second = abs(finite_difference(@sin, 1, 1, struct('step', 0.1)) - exact);
    fourth = abs(finite_difference(@sin, 1, 1, struct('step', 0.1, 'accuracy', 4)) - exact);
    assert_true(fourth < second / 100, 'fourth-order formula is much more accurate');
end

function returns_the_step_used()
    [~, h] = finite_difference(@exp, 100, 2);
    assert_close(h, eps^(1 / 4) * 100, 0, 'default step scales with |x|');
end

function step_study_shows_round_off_for_tiny_steps()
    study = step_study(@exp, 1, 2, exp(1), [1e-1, 1e-4, 1e-7]);
    errors = [study.absolute_error];
    assert_true(errors(2) < errors(1) && errors(2) < errors(3), 'error curve has a minimum');
end

function validates_input()
    assert_error_id(@() finite_difference('sin', 0, 1), 'derivatives:invalidFunction');
    assert_error_id(@() finite_difference(@sin, NaN, 1), 'derivatives:invalidPoint');
    assert_error_id(@() finite_difference(@sin, 0, 0), 'derivatives:invalidOrder');
    assert_error_id(@() finite_difference(@sin, 0, 1, struct('scheme', 'upwind')), ...
                    'derivatives:invalidOptions');
    assert_error_id(@() finite_difference(@sin, 0, 1, struct('accuracy', 3)), ...
                    'derivatives:invalidOptions');
    assert_error_id(@() finite_difference(@sin, 0, 1, struct('step', 0)), ...
                    'derivatives:invalidOptions');
    assert_error_id(@() optimal_step(0, 2), 'derivatives:invalidOrder');
end
