clc
close all
clearvars
%
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );

heinaturbo = load("DATA\heinakuu25Turbot.mat");
A = heinaturbo.heinaturboABS(1:100:end,:);



lambda_step = 2;
A = A([1:24,26:33,35:end],1:lambda_step:end);
A = A([1, 125, 225], :);
A = normalize(A,2,"zscore");
%

opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
opts.lambda = opts.lambda(1:lambda_step:end, :); %mikrometri

 % * opts.tsize;
opts.m_water = 1.331;
opts.m_yeast = 1.4;
opts.t = (1:3)';
angle = asin(0.22);
opts.theta_s = angle;
%Mean = 0.510661904785487, 2.021133979490599, 1.714290351794788, 0.335310078202355
opts.NW = 0.510661904785487;
opts.m_yeast = 1.4;
opts.Dmu = 0.1+0.05*opts.t;
opts.Dsigma = 0.5;

opts.D = linspace(0.0001,35,300);

for i = 1:1:1

[I1, numError, D, N] = totalintensity_fun(opts);
subplot(1,2,1); hold on; grid on;
plot(opts.lambda, I1); plot(opts.lambda, A, 'y.-', LineWidth=1.5)
subplot(1,2,2); hold on; grid on;
plot(D,N)
pause(0.01)
end


%%
% PCA
%[coeff, score, latent, tsquared, explained, mu] = pca(A);

% Ensimmäiset kolme pääkomponenttia
%score3 = score(:,4);
%coeff3 = coeff(:,4);

% Rekonstruktio käyttäen vain kolmea pääkomponenttia
%heinaturbo_3PC = score3 * coeff3' + mu;

opts.muW = 1.714290351794788;
[I1, numError, I_angle, D, N] = totalintensity_fun(opts);
subplot(1,2,1); hold on; grid on;
plot(opts.lambda, I1'); plot(opts.lambda, data.ydata, 'y.-', LineWidth=1.5)
subplot(1,2,2); hold on; grid on;
plot(D,N, 'b--')

opts.muW = 1;
[I1, numError, I_angle, D, N] = totalintensity_fun(opts);
subplot(1,2,1); hold on; grid on;
plot(opts.lambda, I1'); plot(opts.lambda, data.ydata, 'y.-', LineWidth=1.5)
subplot(1,2,2); hold on; grid on;
plot(D,N)