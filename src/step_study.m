function study = step_study(f, x, order, exact, steps, options)
    % STEP_STUDY Error of finite_difference for each step size in steps.
    %
    %   study = step_study(f, x, order, exact, steps, options)
    %
    %   Returns a struct array with fields h, approximation, absolute_error
    %   and relative_error. Plotting absolute_error against h on log axes
    %   shows the characteristic V: truncation dominates for large h and
    %   round-off for small h.

    if nargin < 6
        options = struct();
    end

    study = struct('h', num2cell(steps(:)'), 'approximation', 0, ...
                   'absolute_error', 0, 'relative_error', NaN);
    for k = 1:numel(steps)
        options.step = steps(k);
        value = finite_difference(f, x, order, options);
        study(k).approximation = value;
        study(k).absolute_error = abs(value - exact);
        if exact ~= 0
            study(k).relative_error = abs(value - exact) / abs(exact);
        end
    end
end
