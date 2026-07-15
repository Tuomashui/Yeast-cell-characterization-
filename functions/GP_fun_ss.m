function [gpdata, K, C] = GP_fun_ss(data, lambda)

% data   : spektri (N x 1)
% lambda : wvl (N x 1)
y = data(:);
lambda = lambda(:);
% GP-hyperparametrit
sigma2 = 0.3;          % prosessin varianssi
ell = 0.2;          % pituusskaala (µm)
sigma_noise2 = 0.2; % kohinavarianssi
% Etäisyysmatriisi
dist = abs(lambda - lambda');
% Matérn 3/2
K = sigma2 * (1 + sqrt(3)*dist/ell) .* exp(-sqrt(3)*dist/ell);
% noise
C = K + sigma_noise2*eye(length(lambda));
% GP-mean
gpdata = K * (C \ y);
end