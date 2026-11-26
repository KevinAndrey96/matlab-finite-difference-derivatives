% FOURTH_DERIVATIVE_DEMO Reproduces the original 2020 exercise, the fourth
% derivative of f(x) = x^5.7 at x = 24, and shows how the step size trades
% truncation error for round-off error.
%
% Run from the repository root:
%   octave-cli examples/fourth_derivative_demo.m
%   matlab -batch "run('examples/fourth_derivative_demo.m')"

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));

f = @(x) x.^5.7;
x = 24;
exact = 5.7 * 4.7 * 3.7 * 2.7 * x^1.7;

fprintf('Fourth derivative of x^5.7 at x = %g, exact value %.10f\n', x, exact);
fprintf('Stencil weights for -2:2: %s\n\n', mat2str(finite_difference_weights(-2:2, 4)));

steps = [1, 0.3, 0.1, 0.059, 0.03, 0.0083, 0.003, 0.001];
fprintf('%10s  %22s  %12s  %12s\n', 'h', 'approximation', 'abs error', 'rel error');
for row = step_study(f, x, 4, exact, steps)
    fprintf('%10.4g  %22.10f  %12.3e  %12.3e\n', row.h, row.approximation, ...
            row.absolute_error, row.relative_error);
end

[value, h] = finite_difference(f, x, 4);
fprintf('\nDefault step h = eps^(1/6) * |x| = %.4g gives %.10f (rel error %.2e)\n', ...
        h, value, abs(value - exact) / exact);
[value, h] = finite_difference(f, x, 4, struct('accuracy', 4));
fprintf('Fourth-order formula, h = %.4g, gives %.10f (rel error %.2e)\n', ...
        h, value, abs(value - exact) / exact);
