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
heinaturbo = heinaturbo([1:24,26:end],:);
data.ydata = heinaturbo(1,1:2:30);
data.ydata = data.ydata / max(data.ydata);
%
opts.t = 1';
opts.tsize = ones(size(opts.t));
opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
opts.lambda = opts.lambda(1:2:30,:); %mikrometri

opts.m_yeast = 1.4; % * opts.tsize;
opts.m_water = 1.331;
angle = asin(0.22);
opts.theta_s = angle;
opts.NW = theta(1);
opts.muW = theta(2);
opts.sigmaW = theta(3);
opts.Dmu = log(theta(4));
opts.Dsigma = theta(5);

opts.D = linspace(0.0001,30,200);
[I1, I_angle, D, N] = totalintensity_fun(opts);
%
figure; hold on; grid on;
plot(opts.lambda, I1'); plot(opts.lambda, data.ydata, 'y.-', LineWidth=1)

%%
%figure
%mesh(D, 1, N)
figure
mesh(linspace(0.956, 1.702, 128), 1:250, heinaturbo)
figure
mesh(linspace(0.956, 1.702, 128), 1:249, heinaturbonorm)
figure
mesh(opts.lambda, opts.t, I_mie1)
%%

