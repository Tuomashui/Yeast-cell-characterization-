clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
        includeFolders = genpath('DATA'); % kaikki alikansiot
    addpath( includeFolders );
%
Y = load('Ydata.mat');
Y = Y.Y;
Y = GP_fun(Y);

t = linspace(0,100,size(Y,1))';
Y = Y(10000,:);

% DATA
data.ydata = Y;
data.xdata = t;

% MODEL
model.ssfun    = @ssfun;
model.sigma2 = 0.5;
model.N      = length(Y);

%PARAMS
%{'par1',initial, min, max, pri_mu, pri_sig, targetflag, localflag}
params = {
    {'D', 5, 0.1, 20};
};

% OPTIONS
options.nsimu      = 30;
options.qcov       = [0.01];
options.method     = 'mh';
options.verbosity  = 0;
options.burnintime = 1;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);

%%
% Tein nyt tolle hiivan solukoolle tämmösen samanlaisen options rakenteen
% niin ehkä helpompi muutella jatkossa mikä on optimoitava theta jne.

med_chain = median(chain);

%options.theta_s = options.theta;
options.matrixSize = 10;
options.lambda = 0.5; %  linspace(0.500,1.1,options.matrixSize);
options.D = med_chain(:,1);
options.mu = 2;
options.sigma = 1;
amplitude = 0;
options.theta_s = 0;
[itot, N, D] = totalintensity_fun(options);

figure; hold on; grid on;

subplot(1,3,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')

subplot(1,3,3)
plot(1:options.matrixSize, itot+amplitude, 'LineWidth', 2)
hold on
plot(1:128, Y, 'LineWidth', 2)
title('Total intensity spectrum')
xlabel('Wavelength index')
ylabel('Intensity')
legend('model','data')