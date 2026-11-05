% theta = [mu, I0, sigma, logSigmaN]
function ss = mie_ssfun(theta, data)
    ss = Inf;
    if any(~isfinite(theta))
        return
    end
    [I, ~, ~, ok] = integral_fun(data, theta(1:5));
    if ~ok || any(~isfinite(I(:)))
        return
    end
    sigma_n = exp(theta(4));
    if ~isfinite(sigma_n) || sigma_n <= 0
        return
    end
    residual = data.ydata(:,2) - I(:);
    n = numel(residual);
    nll = 0.5 * sum((residual / sigma_n).^2) + n * log(sigma_n) + 0.5 * n * log(2*pi);
    ss = 2*nll;  % mcmcstat SSE-style interface with sigma2 = 1
end