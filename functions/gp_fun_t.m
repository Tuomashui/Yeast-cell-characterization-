function [gpdata, matern_covs, t_star] = gp_fun_t(data, t, nPred)
% data: one row per observed time, one column per wavelength or parameter
% t:    actual observation times, in the same row order as data
% gpdata: one row per prediction time, one column per input column

    if nargin < 3
        nPred = 200;
    end

    t = t(:);
    assert(numel(t) == size(data, 1), ...
        'Provide one time value per row of data.');
    assert(numel(t) >= 2 && all(isfinite(t)) && all(diff(t) > 0), ...
        'Observation times must be finite and strictly increasing.');
    assert(all(isfinite(data(:))), 'Data must contain finite values.');

    % Dense prediction grid in the original time units
    t_star = linspace(t(1), t(end), nPred).';

    % Normalize time so ell is a fraction of the total observation span
    timeSpan = t(end) - t(1);
    x = (t - t(1)) / timeSpan;
    x_star = (t_star - t(1)) / timeSpan;

    sigma2 = 1^2;       % GP signal variance
    ell = 0.01;           % Trial length scale: 25% of the observed time span
    sigma_noise2 = 0.1;   % Observation noise variance, in data units squared

    % Matern 3/2 covariance
    kernel = @(d) sigma2 * (1 + sqrt(3)*d/ell) ...
        .* exp(-sqrt(3)*d/ell);

    K = kernel(abs(x - x.'));
    matern_covs = kernel(abs(x_star - x.'));

    % Center each column so the GP fluctuates around its observed mean
    dataMean = mean(data, 1);
    L = chol(K + sigma_noise2 * eye(numel(t)), 'lower');
    alpha = L' \ (L \ (data - dataMean));

    % The same covariance applies to all columns, so one solve handles them all
    gpdata = dataMean + matern_covs * alpha;
end