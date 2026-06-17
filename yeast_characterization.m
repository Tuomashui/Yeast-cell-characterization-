clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
%
Y = load("DATA\itottest.mat");
Y = Y.I_mie;

%Y = Y{100:100:50000,2:end};
%gp_Y = GP_fun(Y');
%Ynorm = normalize(gp_Y, 1, "zscore");
%[coeff, score] = pca(gp_Y);
%Ycomp1 = (coeff(:,2) .* score(:,2)');
% DATA
data.ydata = Y;
data.xdata = linspace(0,1,size(Y,1));
%
%
% MODEL
%    model.ssfun    -2*log(likelihood) function
%    model.priorfun -2*log(pior) prior function
%    model.sigma2   initial error variance
%    model.N        total number of observations
%    model.S20      prior for sigma2
%    model.N0       prior accuracy for S20
%    model.nbatch   number of datasets
model.sigma2 = 1;
model.S20 = 1;
model.N0 = 1;
model.N = length(data.ydata);
model.ssfun    = @ssfun;
%model.priorfun = priorfun(theta) % priorfun(par,pri_mu,pri_sig)


%PARAMS
%{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
params = {
    {'dmax',  5, 0, 10, 7.5, 1};
    {'dmu',     1, 0, 2, 1.5, 1};
    {'dsigma',     1, 0, 2, 0.5, 1};
    %{'theta', pi/180, 0, pi/180*20, 0.1, 0.001};
};

% OPTIONS
options.updatesigma = 0;
options.nsimu      = 10000;
options.qcov       =  diag([0.05^2 0.05^2 0.05^2]);
options.method     = 'am';
options.verbosity  = 0;
options.burnintime = 3000;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);
%%
%clc
%mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:2,[],'dens')
%out=mcmcpred(results, chain, s2chain, data, @modelfun);

%%
%
close all; clc
mean_chain = mean(chain);
    opts.lambda = linspace(0.9, 1.7, 15); %mikrometri
    opts.Dresolution = 0.3; %mikrometri
    opts.Dmax = mean_chain(1);
    opts.Dmin = 0.01;
    opts.mu = mean_chain(2);
    opts.sigma = mean_chain(3);
    opts.theta_s = pi/180 * 10;
    opts.m_yeast = 1.40;
    opts.m_water = 1.33;
[I_mie, D, N] = totalintensity_fun(opts);

%
figure;
subplot(1,3,1); hold on; grid on;
plot(opts.lambda, I_mie, 'b')
plot(opts.lambda, data.ydata, 'y--')
legend('MCMC', 'Test Y')


opts.Dmax = 7;
opts.Dmin = 0.01;
opts.mu = 1.3;
opts.sigma = 1;
[I_mie, D1, N1] = totalintensity_fun(opts);
subplot(1,3,2); hold on; grid on;
plot(D, N);
plot(D1, N1)
legend('MCMC', 'Real', '--')

clc
% Poista burn-in
chain_post = chain(options.burnintime+1:end,:);

% Lambda
lambdaplot = linspace(0.9, 1.7, 15);

% Otanta MCMC:stä
nsamples = 100;
idx = round(linspace(1,size(chain_post,1),nsamples));

I_samples = zeros(nsamples, length(lambdaplot));
opts.lambda = lambdaplot;
for k = 1:nsamples
    opts.Dmax = chain_post(idx(k),1);
    opts.mu = chain_post(idx(k),2);
    opts.sigma = chain_post(idx(k),3);
    I_mie = totalintensity_fun(opts);
    I_samples(k,:) = I_mie;
end

% Posterior statistics
I_mean = mean(I_samples,1);
I_low  = prctile(I_samples,2.5,1);
I_high = prctile(I_samples,97.5,1);

% Plot
subplot(1,3,3); hold on; grid on;

fill([lambdaplot fliplr(lambdaplot)], ...
     [I_low fliplr(I_high)], ...
     [0.8 0.8 1], ...
     'EdgeColor','none', ...
     'FaceAlpha',0.5);

plot(lambdaplot, I_mean, 'b', 'LineWidth',2);
plot(lambdaplot, data.ydata, 'y', 'LineWidth',2);

xlabel('\theta')
ylabel('Intensity')

legend('95% CI', 'Posterior mean', 'Measurement')