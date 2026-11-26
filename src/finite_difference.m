function [derivative, h] = finite_difference(f, x, order, options)
    % FINITE_DIFFERENCE Approximates the order-th derivative of f at x.
    %
    %   derivative = finite_difference(f, x, order)
    %   [derivative, h] = finite_difference(f, x, order, options)
    %
    %   options fields (all optional):
    %     scheme    'central' (default), 'forward' or 'backward'
    %     accuracy  truncation order p of the formula; even for central
    %               schemes (default 2)
    %     step      step size h; defaults to optimal_step(order, accuracy, x)
    %
    %   A central formula of accuracy p uses 2 * floor((order + 1) / 2) - 1 + p
    %   points; one-sided formulas use order + p points. The truncation error
    %   is O(h^p) and the round-off error grows like eps * |f| / h^order, so
    %   the default step balances both.

    if nargin < 4
        options = struct();
    end
    if ~isa(f, 'function_handle')
        error('derivatives:invalidFunction', 'f must be a function handle');
    end
    if ~isnumeric(x) || ~isscalar(x) || ~isreal(x) || ~isfinite(x)
        error('derivatives:invalidPoint', 'x must be a finite real scalar');
    end
    if ~isnumeric(order) || ~isscalar(order) || order < 1 || mod(order, 1) ~= 0
        error('derivatives:invalidOrder', 'order must be a positive integer');
    end
    settings = resolve_options(options, order, x);

    offsets = stencil(settings.scheme, order, settings.accuracy);
    weights = finite_difference_weights(offsets, order);
    h = settings.step;
    samples = arrayfun(@(s) f(x + s * h), offsets);
    derivative = sum(weights .* samples) / h^order;
end

function settings = resolve_options(options, order, x)
    if ~isstruct(options) || ~isscalar(options)
        error('derivatives:invalidOptions', 'options must be a scalar struct');
    end
    settings = struct('scheme', 'central', 'accuracy', 2, 'step', []);
    names = fieldnames(options);
    for k = 1:numel(names)
        if ~isfield(settings, names{k})
            error('derivatives:invalidOptions', 'unknown option %s', names{k});
        end
        settings.(names{k}) = options.(names{k});
    end
    if ~any(strcmp(settings.scheme, {'central', 'forward', 'backward'}))
        error('derivatives:invalidOptions', 'scheme must be central, forward or backward');
    end
    accuracy = settings.accuracy;
    if ~isnumeric(accuracy) || ~isscalar(accuracy) || accuracy < 1 || mod(accuracy, 1) ~= 0 || ...
       (strcmp(settings.scheme, 'central') && mod(accuracy, 2) ~= 0)
        error('derivatives:invalidOptions', ...
              'accuracy must be a positive integer, and even for central schemes');
    end
    if isempty(settings.step)
        settings.step = optimal_step(order, accuracy, x);
    elseif ~isnumeric(settings.step) || ~isscalar(settings.step) || ~(settings.step > 0)
        error('derivatives:invalidOptions', 'step must be a positive scalar');
    end
end

function offsets = stencil(scheme, order, accuracy)
    switch scheme
        case 'central'
            radius = floor((order + 1) / 2) - 1 + accuracy / 2;
            offsets = -radius:radius;
        case 'forward'
            offsets = 0:order + accuracy - 1;
        otherwise
            offsets = -(order + accuracy - 1):0;
    end
end
