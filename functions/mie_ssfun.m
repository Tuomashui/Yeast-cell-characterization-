% theta = [mu, I0, sigma, logSigmaN]
function ss = mie_ssfun(theta, data)
    [I, ~, numError] = integral_fun(data, theta(1:4));

    if ~isfinite(numError) || numError > 0.05 ...
            || any(~isfinite(I(:)))
        ss = Inf;
        return
    end

    sigma_n = exp(theta(5));
    if ~isfinite(sigma_n) || sigma_n <= 0
        ss = Inf;
        return
    end

    sigma_n = exp(theta(5));
    size(I);
    size(data.ydata(:,2));
    residual = data.ydata(:,2) - I(:);
    n = numel(residual);
    nll = 0.5 * sum((residual / sigma_n).^2) + n * log(sigma_n) + 0.5 * n * log(2*pi);
    ss = 2* nll;  % mcmcstat SSE-style interface with sigma2 = 1
end