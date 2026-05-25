clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
%
Y = load('DATA\Ydata.mat');
Y = Y.Y;
t = linspace(0,100,size(Y,1))';
Y = Y(10000,1:1:128);

% DATA
data.ydata = Y;
data.xdata = t;
%%
% MODEL
model.ssfun    = @ssfun;
model.sigma2 = 1;
model.N      = length(Y);

%PARAMS
%{'par1',initial, min, max, pri_mu, pri_sig, targetflag, localflag}
    % options.Dresolution = theta(1); % MAX 5
    % options.mu = theta(2);
    % options.sigma = theta(3);
    % I0 = theta(4);
    % angle = theta(5);
params = {
    {'Dresolution', 0.322425360042622, 0.001, 2};
    {'Dmu', 5.147646883096468, 0.01, 7};
    {'Dsigma', 1.259367842346426, 0.01, 10};
    {'I0', -0.000000405281872, -10, 10};
    {'angle', 1.452626882769300, -2*pi, 2*pi};
};

% OPTIONS
options.nsimu      = 50;
options.qcov       = [0.001; 0.001; 0.001; 0.001; 0.001];
options.method     = 'mh';
options.verbosity  = 1;
options.burnintime = 5;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);


%%
% Tein nyt tolle hiivan solukoolle tämmösen samanlaisen options rakenteen
% niin ehkä helpompi muutella jatkossa mikä on optimoitava theta jne.

med_chain = mean(chain);
%med_chain = [0.322425360042622,5.147646883096468,1.259367842346426,-0.000000405281872]; % pi/3
% 30000 sim: [0.187481947193358,5.040875826462847,1.177835159927379,-0.000000048610766,1.452626882769300];
% [1.004514689873569,5.791168520946802,0.124902456045794,-0.228446740276373,0.011237256762991]
options.lambda = linspace(0.95, 1.7, 128);
options.Dresolution = med_chain(1);
options.mu = med_chain(2);
options.sigma = med_chain(3);
I0 = med_chain(4);
options.theta_s = pi; %med_chain(5);
itot = totalintensity_fun(options);
%Absorbance = -log(itot./I0);
figure; hold on; grid on;
plot(options.lambda, itot)
plot(linspace(0.95, 1.7, 128), Y)