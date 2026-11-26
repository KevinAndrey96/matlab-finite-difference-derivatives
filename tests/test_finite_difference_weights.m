function tests = test_finite_difference_weights()
    tests = {@reproduces_classic_central_stencils, @reproduces_one_sided_stencils, ...
             @supports_non_uniform_offsets, @rejects_invalid_stencils};
end

function reproduces_classic_central_stencils()
    assert_equal(finite_difference_weights(-1:1, 1), [-1, 0, 1] / 2, 'first derivative');
    assert_equal(finite_difference_weights(-1:1, 2), [1, -2, 1], 'second derivative');
    assert_equal(finite_difference_weights(-2:2, 3), [-1, 2, 0, -2, 1] / 2, 'third derivative');
    assert_equal(finite_difference_weights(-2:2, 4), [1, -4, 6, -4, 1], 'fourth derivative');
    assert_equal(finite_difference_weights(-2:2, 1), [1, -8, 0, 8, -1] / 12, 'fourth-order first');
end

function reproduces_one_sided_stencils()
    assert_equal(finite_difference_weights(0:1, 1), [-1, 1], 'forward difference');
    assert_equal(finite_difference_weights(0:2, 1), [-3, 4, -1] / 2, 'second-order forward');
    assert_equal(finite_difference_weights(-1:0, 1), [-1, 1], 'backward difference');
end

function supports_non_uniform_offsets()
    weights = finite_difference_weights([-1, 0, 2], 1);
    cubic_free = @(s) 3 + 2 * s - s.^2;
    assert_close(sum(weights .* cubic_free([-1, 0, 2])), 2, 1e-12, 'exact for quadratics');
end

function rejects_invalid_stencils()
    assert_error_id(@() finite_difference_weights([0, 0, 1], 1), 'derivatives:invalidStencil');
    assert_error_id(@() finite_difference_weights(-1:1, 3), 'derivatives:invalidStencil');
    assert_error_id(@() finite_difference_weights(-1:1, 1.5), 'derivatives:invalidOrder');
end

function assert_equal(actual, expected, label)
    if ~isequal(size(actual), size(expected)) || any(abs(actual - expected) > 1e-12)
        error('tests:notEqual', '%s: expected %s, got %s', label, mat2str(expected, 6), ...
              mat2str(actual, 6));
    end
end
