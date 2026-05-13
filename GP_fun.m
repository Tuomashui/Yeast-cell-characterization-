function gpdata = GP_fun(data)
    % GAUSSIAN PROCESS
    % GP ajan yli jokaiselle aallonpituudelle
    % Data: msc_snv_nn (wavelength x time)
    [wvl, time] = size(data);
    t = (1:time)';
    t_star = linspace(1, time, time)';  % sama aikaväli (interpolointi)
    
    sigma2 = 0.01^2;
    ell = 0.001;
    sigma_noise2 = 0.01^2;
    % Tallennetaan GP-ennusteet
    mu_exp_all = zeros(wvl, time);
    
    dist = abs(t - t');
    I = eye(time);
    for i = 1:wvl
        y = data(i,:)';
        % Exponential kernel
        K = sigma2 * exp(-dist / ell);
        K_noise = K + sigma_noise2 * I;
        % Cholesky-hajotelma
        L = chol(K_noise, 'lower');
        alpha = L' \ (L \ y);
        % GP ennuste
        mu_exp = K * alpha;
        mu_exp_all(i, :) = mu_exp';  % tallenna riville
    end
    gpdata = mu_exp_all(:,1:end) + abs(min(min(mu_exp_all)));
end