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

opts.t = (1:5)';
opts.lambda = linspace(0.956, 1.702, 50)'; %mikrometri
opts.Dmax = 12.5;
opts.Dresolution = 0.1; %mikrometri
opts.Dmu = 0.2 + 0.05*opts.t;
opts.Dsigma = 1 * ones(size(opts.t));
opts.m_yeast = 1.40;
opts.m_water = 1.33;
opts.theta_s = pi/180 * asind(0.22);
for i = 1:1:1
    tic
    [I_mie, D, N] = totalintensity_fun(opts);
    toc
    %plot(opts.lambda, I_mie(:,:)); title('Intensity'); hold on
    %axis equal
    %plot(D,N); hold on
    %pause(0.3)
end
figure
mesh(D, 1:5, N)
figure
mesh(linspace(0.956, 1.702, 128), 1:250, heinaturbo)
figure
mesh(linspace(0.956, 1.702, 128), 1:249, heinaturbonorm)
figure
mesh(opts.lambda, opts.t, I_mie)
