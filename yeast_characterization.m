clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );


% Parametrit
% jos tämä on kulma radiaaneina, niin 2pi on koko pallon ympäri tms, ehkä
% pelkkä pi riittäisi, koska interferenssikuvio taitaa olla symmetrinen
% tuossa kun on tarpeeksi "sample" pisteitä niin tulee ihan nätti käppyrä
theta_s = linspace(0, 2*pi, 3*1024); %linspace(0, pi/32, 128); % 956nm - 1200nm testinä
lambda = 0.985;
itot = zeros(1,128);
D = linspace(1,15,128);
r = D/2;
mu = log(5);
sigma = 0.3;
N = lognpdf(D, mu, sigma);
N = N ./ trapz(D, N);
%%%%%%%%%%%%%%%%%%%%%%%%%%
% size param
x_vec = 2*pi*r ./ lambda;

for i = 1:size(theta_s,2)
    theta = theta_s(:,i);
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
title('Total intensity')
xlabel('angle')
ylabel('Intensity')