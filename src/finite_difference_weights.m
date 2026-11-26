function weights = finite_difference_weights(offsets, order)
    % FINITE_DIFFERENCE_WEIGHTS Weights w so that sum(w .* f(x + s * h)) / h^order
    % approximates the order-th derivative of f at x.
    %
    %   weights = finite_difference_weights(offsets, order)
    %
    %   offsets  distinct integer or real stencil offsets s (row vector)
    %   order    derivative order d, with numel(offsets) > d
    %
    %   The weights solve the Taylor matching conditions
    %   sum_j w_j s_j^k / k! = (k == d) for k = 0 .. numel(offsets) - 1,
    %   which makes the formula exact for polynomials of that degree.
    %   For example finite_difference_weights(-2:2, 4) returns [1 -4 6 -4 1].

    if ~isnumeric(offsets) || ~isvector(offsets) || ~isreal(offsets) || ...
       numel(unique(offsets)) ~= numel(offsets)
        error('derivatives:invalidStencil', 'offsets must be distinct real numbers');
    end
    if ~isnumeric(order) || ~isscalar(order) || order < 0 || mod(order, 1) ~= 0
        error('derivatives:invalidOrder', 'order must be a non-negative integer');
    end
    points = numel(offsets);
    if points <= order
        error('derivatives:invalidStencil', ...
              'a derivative of order %d needs at least %d points', order, order + 1);
    end

    powers = (0:points - 1)';
    vandermonde = bsxfun(@power, offsets(:)', powers) ./ factorial(powers);
    target = zeros(points, 1);
    target(order + 1) = 1;
    weights = (vandermonde \ target)';
    weights(abs(weights) < 1e-12 * max(abs(weights))) = 0;
    integer_weights = round(weights);
    if all(abs(weights - integer_weights) < 1e-10)
        weights = integer_weights;
    end
end
