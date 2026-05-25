clc
% close all
clearvars

    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );

    includeFolders = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders );


options.lambda = linspace(.9,2,100);
options.Dmax = 25;
options.mu = 2;
options.sigma = 0.1;
amplitude = 0;
options.theta_s = linspace(-0.2,+0.2,50); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
options.theta_s = linspace(-0.2,2*pi+0.2,100);
tic
[itot, N, D, I1, I2] = totalintensity_fun(options);
toc
figure; hold on; grid on;
subplot(1,2,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')

figure;
mesh(options.lambda, options.theta_s, log((itot)));
xlabel('Lambda')
ylabel('angle')
zlabel('Intensity')

% figure
% polarplot(options.theta_s,itot(1:40,:)) 