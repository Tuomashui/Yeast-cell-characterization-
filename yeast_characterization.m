clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
%
Y = load('DATA\Ydata.mat');
Y = Y.Y;
Y = GP_fun(Y);

t = linspace(0,100,size(Y,1))';
Y = Y(10000,:);

% DATA
data.ydata = Y;
data.xdata = t;

% MODEL
model.ssfun    = @ssfun;
model.sigma2 = 1;
model.N      = length(Y);

%PARAMS
%{'par1',initial, min, max, pri_mu, pri_sig, targetflag, localflag}
params = {
    {'D', 5, 0.1, 20};
    {'mu', 1, 0.1, 5};
    {'sigma', 1, 0.01, 2};
    {'amplitude', 1, 0.1, 10};
    {'theta', pi/2, 0, pi};
};

% OPTIONS
options.nsimu      = 30000;
options.qcov       = [0.01; 0.01; 0.01; 0.01; 0.001];
options.method     = 'mh';
options.verbosity  = 0;
options.burnintime = 4000;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);

%%
% Tein nyt tolle hiivan solukoolle tämmösen samanlaisen options rakenteen
% niin ehkä helpompi muutella jatkossa mikä on optimoitava theta jne.

med_chain = median(chain);

options.D = med_chain(1);
options.mu = med_chain(2);
options.sigma = med_chain(3);
amplitude = med_chain(4);
options.theta_s = med_chain(5);
[itot, N, D] = totalintensity_fun(options);

figure; hold on; grid on;

subplot(1,3,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')

subplot(1,3,3)
plot(1:128, itot+amplitude, 'LineWidth', 2)
hold on
plot(1:128, Y, 'LineWidth', 2)
title('Total intensity spectrum')
xlabel('Wavelength index')
ylabel('Intensity')
legend('model','data')