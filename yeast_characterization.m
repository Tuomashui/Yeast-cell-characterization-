clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
%
Y = load('DATA\Ydata.mat');
Y = Y.Y;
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
    % options.Dresolution = theta(1); % MAX 5
    % options.mu = theta(2);
    % options.sigma = theta(3);
    % I0 = theta(4);
params = {
    {'Dresolution', 0.1, 0.01, 5};
    {'Dmu', 5, 0.1, 20};
    {'Dsigma', 1, 0.01, 1.5};
    {'I0', 0, -5, 5};
};

% OPTIONS
options.nsimu      = 10;
options.qcov       = [0.01; 0.01; 0.01; 0.01];
options.method     = 'mh';
options.verbosity  = 0;
options.burnintime = 1;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);

%%
% Tein nyt tolle hiivan solukoolle tämmösen samanlaisen options rakenteen
% niin ehkä helpompi muutella jatkossa mikä on optimoitava theta jne.

med_chain = median(chain);


options.lambda = linspace(0.95, 1.7, 128);
options.Dresolution = med_chain(:,1);
options.mu = med_chain(:,2);
options.sigma = med_chain(:,3);
I0 = med_chain(:,4);
options.theta_s = pi/3;
[itot, N, D] = totalintensity_fun(options);
Absorbance = -log(itot./I0);
figure; hold on; grid on;
plot(options.lambda, Absorbance)
plot(options.lambda, Y)