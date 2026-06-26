clc
close all
clearvars
%
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );

heinaturbo = load("DATA\heinakuu25Turbot.mat");
heinaturbo = heinaturbo.heinaturboABS(1:100:end,:);
heinaturbonorm = normalize(heinaturbo,1,"zscore");
heinaturbonorm = heinaturbonorm([1:24,26:end], :);

opts.t = (1:1)';
opts.lambda = linspace(0.956, 1.702, 5)'; %mikrometri
opts.D = 0.1:1:10;
opts.Dmu = 0.2 + 0.05*opts.t;
opts.Dsigma = 5 * ones(size(opts.t));
opts.m_yeast = 1.40;
opts.m_water = 1.33;
opts.theta_s = pi/180 * asind(0.22);

opts.D = linspace(0.001, 5, 10);
[I_mie, D, N] = totalintensity_fun(opts);
plot(opts.lambda, (I_mie(end,:))); title('Intensity'); hold on

opts.D = linspace(0.001, 5, 500);
[I_mie1, D, N] = totalintensity_fun(opts);
plot(opts.lambda, (I_mie1(end,:)), 'r--'); title('Intensity'); hold on


%%
%figure
%mesh(D, 1, N)
figure
mesh(linspace(0.956, 1.702, 128), 1:250, heinaturbo)
figure
mesh(linspace(0.956, 1.702, 128), 1:249, heinaturbonorm)
figure
mesh(opts.lambda, opts.t, I_mie)
%%

