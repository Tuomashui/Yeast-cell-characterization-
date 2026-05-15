clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );


% Parametrit
theta_s = linspace(0, pi/32, 128); % 956nm - 1200nm testinä
itot = zeros(1,128);

for i = 1:size(theta_s,2)
    theta = theta_s(:,i);
    lambda = 515;
    D = linspace(1,15,128);
    r = D/2;
    mu = log(5);
    sigma = 0.3;
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    N = lognpdf(D, mu, sigma);
    N = N ./ trapz(D, N);
    % size param
    x_vec = 2*pi*r ./ lambda;
    % Mie
    [an, bn] = mie_ab(x_vec);
    [i1, i2] = mieIntensity(theta, an, bn); % eivät olleet ihan triviaaleja funktioita 
    
    I_mie = 0.5 * (i1 + i2);
    I_weighted = N .* I_mie;
    I_total = trapz(D, I_weighted);
    itot(i) = I_total; % tallentaa jokaisen integraalin arvon omaan listaan
end
fprintf('Total intensity = %g\n', I_total);

figure; hold on; grid on;
subplot(1,3,1)
plot(D, N, 'LineWidth',2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')
subplot(1,3,2)
plot(D, I_weighted, 'LineWidth',2)
xlabel('Diameter (\mum)')
ylabel('Weighted scattering')
title('Cell size distribution')
subplot(1,3,3)
plot(theta_s, itot, 'LineWidth',2)