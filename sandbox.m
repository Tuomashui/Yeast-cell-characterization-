clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );
opts.lambda = linspace(0.9, 1.7, 20); %mikrometri
opts.Dresolution = 0.3; %mikrometri
opts.Dmax = 7;
opts.Dmin = 0.01;
opts.mu = 1.3;
opts.sigma = 1;
opts.theta_s = pi/180 * 10;
opts.m_yeast = 1.40;
opts.m_water = 1.33;

for i = 1:0.1:10
    tic
    opts.Dmax = 0.1 + i;
    [I_mie, D, N] = totalintensity_fun(opts);
    toc
    plot(opts.lambda, I_mie); title('Intensity'); hold on
    title(num2str(opts.Dmax))
    %plot(N); hold on
    pause(0.1)
end
legend('1', '2', '3')

%%

normalize(kilju)