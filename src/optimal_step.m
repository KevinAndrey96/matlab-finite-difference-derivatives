function h = optimal_step(order, accuracy, x)
    % OPTIMAL_STEP Step size that balances truncation and round-off errors.
    %
    %   h = optimal_step(order, accuracy, x)
    %
    %   For a formula of truncation order p for the d-th derivative, the
    %   total error behaves like C1 h^p + C2 eps / h^d, which is smallest
    %   when h is proportional to eps^(1 / (d + p)). The step is scaled by
    %   max(1, |x|) so it stays meaningful far from the origin.

    if nargin < 3
        x = 0;
    end
    if ~isnumeric([order, accuracy]) || any([order, accuracy] < 1) || ...
       any(mod([order, accuracy], 1) ~= 0)
        error('derivatives:invalidOrder', 'order and accuracy must be positive integers');
    end
    h = eps^(1 / (order + accuracy)) * max(1, abs(x));
end
