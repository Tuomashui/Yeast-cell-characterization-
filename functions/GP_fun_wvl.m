function [gpdata, matern_covs] = GP_fun_wvl(data)
    % GAUSSIAN PROCESS
    % GP ajan yli jokaiselle aallonpituudelle
    % Data: (time x wvl)
    [timeSize, wvlsize] = size(data);
    wvl = (1:wvlsize)';
    wvl_star = linspace(0, wvlsize, wvlsize)';  % sama aikaväli (interpolointi)
    
    sigma2 = 0.2^2;
    ell = 10;
    sigma_noise2 = 0.2;
    % Tallennetaan GP-ennusteet
    mu_matern_all = zeros(timeSize, wvlsize);
    
    dist = abs(wvl - wvl');
    dist_star = abs(wvl_star - wvl');
    I = eye(wvlsize);

    % Matern kernel
    matern_cov = sigma2 * (1 + sqrt(3)*dist/ell) .* exp(-sqrt(3)*dist/ell);
    matern_covs = sigma2 * (1 + sqrt(3)*dist_star/ell) .* exp(-sqrt(3)*dist_star/ell);
    matern_noise = matern_cov + sigma_noise2 * I;
    for t = 1:timeSize
        y = data(t,:)';
        % GP Prediction
        mu_matern = matern_covs * (matern_noise \ y);
        mu_matern_all(t, :) = mu_matern';  % tallenna riville
    end
    gpdata = mu_matern_all(:,:);
end