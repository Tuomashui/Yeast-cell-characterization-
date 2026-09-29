function ss = mie_ssfun(theta, data)
    % Measured spectrum
    y = data.ydata(:,2);
    y = y(:);
    % Mie/integral model
    [Intensity, ~, numerror] = integral_fun(data, theta);
    Intensity = Intensity(:);
    % Check dimensions
    residual = y - Intensity;
    % Sum of squared errors
    ss = sum(residual.^2);
    % Safety check
    if ~isfinite(ss)
        ss = 1e100;
    end

end