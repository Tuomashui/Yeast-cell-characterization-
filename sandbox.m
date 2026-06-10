clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );


options.lambda = 1:0.05:1.15; %mikrometri
options.Dresolution = 0.1; %mikrometri
options.mu = 1;
options.sigma = 1;
options.theta_s = linspace(0.1, pi+0.1, 100);
itot_save = [];

tic
[I_mie, D, N] = totalintensity_fun(options);
toc
%%
figure; hold on; grid on;
subplot(1,2,1)
plot(options.theta_s, I_mie); title('itot')
subplot(1,2,2)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)') ; title('Cell size distribution')
