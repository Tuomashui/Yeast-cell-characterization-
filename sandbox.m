clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );


options.lambda = 1;
options.Dresolution = 0.5; % MAX 25
options.mu = 3;
options.sigma = 1;
options.theta_s = linspace(0.01, pi, 50); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
tic
[itot, D, N, I_mie, K_abs, K_ext, K_sca] = totalintensity_fun(options);
toc

figure; hold on; grid on;
subplot(3,2,1)
plot(itot); title('itot')
subplot(3,2,2)
plot(I_mie); title('I_{mie}')
subplot(3,2,3)
plot(K_abs); title('K_{abs}')
subplot(3,2,4)
plot(K_ext); title('K_{ext}')
subplot(3,2,5)
plot(K_sca); title('K_{sca}')
subplot(3,2,6)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)') ; title('Cell size distribution')
