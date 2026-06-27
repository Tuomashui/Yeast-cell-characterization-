clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
%
Y = load("DATA\turbo_kilju_täysi.mat");
Y = Y.data;
Y = Y{2:10:24000,2:end};
Y = normalize(Y,1,"zscore");
Y = Y + abs(min(Y));
Y = log10(Y);
opts.lambda = linspace(0.956, 1.702, 128);
opts.lambda = opts.lambda(:, [2]);

%Y = Y{100:100:50000,2:end};
%gp_Y = GP_fun(Y');
%Ynorm = normalize(gp_Y, 1, "zscore");
%[coeff, score] = pca(gp_Y);
%Ycomp1 = (coeff(:,2) .* score(:,2)');
% DATA

data.ydata = GP_fun(Y(300:2000,2));

%
%%
% MODEL
%    model.ssfun    -2*log(likelihood) function
%    model.priorfun -2*log(pior) prior function
%    model.sigma2   initial error variance
%    model.N        total number of observations
%    model.S20      prior for sigma2
%    model.N0       prior accuracy for S20
%    model.nbatch   number of datasets
model.sigma2 = 0.5;
model.S20 = 1;
model.N0 = 1;
model.N = length(data.ydata);
model.nbatch = 1;
model.modelfun = @modelfun;
%model.priorfun = priorfun(theta) % priorfun(par,pri_mu,pri_sig)


%PARAMS
%{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
params = {
    {'dmax',  7, 6, 9, 7, 0.25};
    %{'dmu',     1.1, 1, 1.5, 1.4, 0.2};
    %{'dsigma',     1, 0.75, 1.3, 1.1, 0.25};
    %{'theta', pi/180, 0, pi/180*10, 0.1, 0.1};
    %{'hiivarefraktio', 1.4, 1.2, 1.5, 1.35, 0.05};
    %{'baseline', 0, -2, 2, 0, 1}

};

% OPTIONS
options.nsimu      = 10000;
options.qcov       =  diag([0.05^2 0.05^2 0.05^2]);
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 3000;
%
% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);



%%
mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:size(params,1),[],'acf')
mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:size(params,1),[],'hist', 100, 'lognor')

out=mcmcpred(results,chain(options.burnintime:10:options.nsimu,:), s2chain(options.burnintime:10:end,:), data, @modelfun);
figure; subplot(1,2,1); hold on;
mcmcpredplot(out, data, Y)
%
mean_chain = mean(chain);
    opts.lambda = linspace(0.9, 1.7, 12); %mikrometri
    opts.Dresolution = 0.3; %mikrometri
    opts.Dmax = mean_chain(1);
    opts.Dmin = 0.01;
    opts.mu = mean_chain(2);
    opts.sigma = mean_chain(3);
    opts.theta_s = pi/180 * pi;
    opts.m_yeast = 1.44;
    opts.m_water = 1.33;
[~, D, N] = totalintensity_fun(opts);



opts.Dmax = 7;
opts.Dmin = 0.01;
opts.mu = 1.3;
opts.sigma = 1;
[I_mie, D1, N1] = totalintensity_fun(opts);
subplot(1,2,2); hold on; grid on;
plot(D, N);
plot(D1, N1)
legend('MCMC', 'Real')
%%
clc
C = chain(options.burnintime:1:end,:);

ssq = zeros(size(C,1),1);

for i = 1:size(C,1)
    % mcmcssfun(par,data,local,modelfun)
    ssq(i) = mcmcssfun(C(i,:), data, [0,0,0], @modelfun);
end

[~, idx] = min(ssq);
map = C(idx,:);