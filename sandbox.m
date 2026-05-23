clc
close all
clearvars

    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );

    includeFolders = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders );


options.lambda = linspace(0.9,1.7,128);
options.Dresolution = 0.5; % MAX 25
options.mu = 2;
options.sigma = 1;
amplitude = 0;
options.theta_s = pi/3; %linspace(0.05,pi+0.05,100); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
tic
[itot, N, D] = totalintensity_fun(options);
toc
I0 = 1;
Absorbance = -log(itot./I0);


figure; hold on; grid on;
subplot(1,2,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')
figure;
plot(options.lambda, Absorbance)
%mesh(options.lambda, options.theta_s, log(real(itot)));
%xlabel('Lambda')
%ylabel('angle')
%zlabel('Intensity')

% figure
% polarplot(options.theta_s,itot(1:40,:)) 