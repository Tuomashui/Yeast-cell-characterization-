clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
%
Y = load("DATA\Ydata.mat");
Y = Y.Y;
t = linspace(0.01,pi,size(Y,2))';
% DATA
data.ydata = log(Y(8000,:));
data.xdata = t(1:500:end,:);
%%
% MODEL
%    model.ssfun    -2*log(likelihood) function
%    model.priorfun -2*log(pior) prior function
%    model.sigma2   initial error variance
%    model.N        total number of observations
%    model.S20      prior for sigma2
%    model.N0       prior accuracy for S20
%    model.nbatch   number of datasets

model.ssfun    = @ssfun;
%model.priorfun = priorfun(theta) % priorfun(par,pri_mu,pri_sig)
model.sigma2 = 1;
model.S20 = 0.02;
model.N0 = 0.001;
model.N = length(Y);

%PARAMS
%{'par1',initial, min, max, pri_mu, pri_sig, targetflag, localflag}
params = {
    {'Dmu', 1.5, 0.5, 4, 3, 0.001};
    {'Dsigma', 1.5, 0.5, 2.5, 1, 0.001};
    {'Dres', 1, 0.1, 1, 0.5, 0.001}
};

% OPTIONS
options.nsimu      = 5000;
options.qcov       = [0.002; 0.002; 0.002];
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 4000;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);
%%
clc
mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:3,[],'dens')
%out=mcmcpred(results, chain, s2chain, data, @modelfun);
%mcmcpredplot(out)
%%
%
mean_chain = mean(chain);
opt.lambda = 1;
opt.Dresolution = mean_chain(3);
opt.mu = mean_chain(1); % 3
opt.sigma = mean_chain(2); % 1
opt.theta_s = linspace(0.01, pi, 128);
[itot, D, N, I_mie, K_abs, K_ext, K_sca] = totalintensity_fun(opt);

%
figure; hold on; grid on;
plot(opt.theta_s, log(itot))
plot(opt.theta_s, log(Y(8000,:)), 'y')
legend('MCMC itot', 'itot_test')

%%

% Poista burn-in
chain_post = chain(options.burnintime+1:end,:);

% Otetaan harvennettu otos nopeuden vuoksi
nsamples = 300;
idx = round(linspace(1,size(chain_post,1),nsamples));
theta_plot = linspace(0.01, pi, 128);
I_samples = zeros(nsamples, length(theta_plot));

for k = 1:nsamples
    opt.lambda = 1;
    opt.Dresolution = chain_post(idx(k),3);
    opt.mu = chain_post(idx(k),1);
    opt.sigma = chain_post(idx(k),2);
    opt.theta_s = theta_plot;
    [itot, D, N, I_mie, K_abs, K_ext, K_sca] = totalintensity_fun(opt);
    I_samples(k,:) = itot;
end

% Posterior statistics
I_mean  = mean(I_samples,1);
I_low   = prctile(I_samples,2.5,1);
I_high  = prctile(I_samples,97.5,1);

% Plot

figure; hold on; grid on;

% 95% envelope
fill([theta_plot fliplr(theta_plot)], ...
     [I_low fliplr(I_high)], ...
     [0.8 0.8 1], ...
     'EdgeColor','none', ...
     'FaceAlpha',0.5);

% Mean prediction
plot(theta_plot, I_mean, 'b', 'LineWidth',2);

% Measurement
plot(theta_plot, Y, 'y', 'LineWidth',2);

xlabel('\theta')
ylabel('Intensity')

legend('95% CI', 'Posterior mean', 'Measurement')