clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
heinaturbo = heinaturbo.heinaturboABS(1000:100:7000,:);
heinaturbonorm = normalize(heinaturbo([1:24,26:end],:),1,"zscore");
heinaturbo = heinaturbo(1:60, 1:end);
data.ydata = heinaturbo + abs(min(heinaturbo));
data.xdata = 1;
%%
%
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
    {'dmax',  7, 0.5, 10, 7, 1};
    %{'dmu',     1.1, 1, 1.5, 1.4, 0.2};
    %{'dsigma',     1, 0.75, 1.3, 1.1, 0.25};
    %{'theta', pi/180, 0, pi/180*10, 0.1, 0.1};
    %{'hiivarefraktio', 1.4, 1.2, 1.5, 1.35, 0.05};
    %{'baseline', 0, -2, 2, 0, 1}

};

% OPTIONS
options.nsimu      = 10000;
options.qcov       =  diag([0.01^2]);
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 3000;
%
% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);



%%
clc
mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:size(params,1),[],'acf')
mcmcplot(chain(options.burnintime:10:options.nsimu,:),1:size(params,1),[],'hist', 100, 'lognor')

out=mcmcpred(results,chain(options.burnintime:10:options.nsimu,:), s2chain(options.burnintime:10:end,:), data, @modelfun);
figure; subplot(1,2,1); hold on;
%mcmcpredplot(out, data, data)
%
mean_chain = mean(chain);
    opts.lambda = 0.956; %mikrometri
    opts.Dresolution = 0.3; %mikrometri
    opts.Dmax = mean_chain(1);
    opts.Dmin = 0.01;
    opts.Dmu = 1;
    opts.Dsigma = 1;
    opts.theta_s = pi/180 * asind(0.22);
    opts.m_yeast = 1.44;
    opts.m_water = 1.33;
[I_mie, D, N] = totalintensity_fun(opts);

plot(data.xdata, data.ydata)
hold on
plot(data.xdata, I_mie)
%%
clc
C = chain(options.burnintime:1:end,:);

ssq = zeros(size(C,1),1);

for i = 1:size(C,1)
    % mcmcssfun(par,data,local,modelfun)
    ssq(i) = mcmcssfun(C(i,:), data, [0], @modelfun);
end

[~, idx] = min(ssq);
map = C(idx,:);