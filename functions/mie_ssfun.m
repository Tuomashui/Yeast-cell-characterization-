function ss = mie_ssfun(theta, data)
    % Measured spectrum
    y = data.ydata(:,2);

    % Mie/integral model
    [Intensity, ~, numerror] = integral_fun(data, theta);

    residual = y - Intensity;
    % Sum of squared errors
    ss = sum(sum(residual.^2));
 
end