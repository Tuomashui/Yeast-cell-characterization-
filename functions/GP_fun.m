function gpdata = GP_fun(data)
    % GAUSSIAN PROCESS
    % GP ajan yli jokaiselle aallonpituudelle
    % Data: msc_snv_nn (wavelength x time)
    [wvl, time] = size(data);
    t = (1:time)';
    t_star = linspace(1, time, time)';  % sama aikaväli (interpolointi)
    
    sigma2 = 3^2;
    ell = 3;
    sigma_noise2 = 3;
    % Tallennetaan GP-ennusteet
    mu_matern_all = zeros(wvl, time);
    
    dist = abs(t - t');
    dist_star = abs(t_star - t');
    I = eye(time);
    for i = 1:wvl
        y = data(i,:)';
        % Exponential kernel
        matern_cov = sigma2 * (1 + sqrt(3)*dist/ell) .* exp(-sqrt(3)*dist/ell);
        matern_covs = sigma2 * (1 + sqrt(3)*dist_star/ell) .* exp(-sqrt(3)*dist_star/ell);
        matern_noise = matern_cov + sigma_noise2 * I;
        % GP Prediction
        mu_matern = matern_covs * (matern_noise \ y);
        mu_matern_all(i, :) = mu_matern';  % tallenna riville
    end
    gpdata = mu_matern_all(:,1:end) + abs(min(min(mu_matern_all)));
end