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

lambdastep = 1;
A = A([1:24,26:33,35:end],1:lambdastep:end);
A = A(:, :);
%A = normalize(A,1);
%%
data.ydata = A(:,:);
data.xdata = (1:5)'; % Rivivektori

lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:lambdastep:end,:); %mikrometri
opts.t = data.xdata;
opts.Dmu = 2 + 0.1*opts.t;
opts.Dsigma = 0.1 - 0.02*opts.t;

wvl = length(lambda);
data.ydata = [lambda, data.ydata'];
data.Intensity = zeros(0,0);


for i = 1:wvl
    I = mie_fun(lambda(i));
    data.mie(i,:) = I;
end

[Intensity, D, N] = integral_fun(data, opts);
%%
mesh(lambda, D, data.mie')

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