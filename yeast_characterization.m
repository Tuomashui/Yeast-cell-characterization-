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
heinaturbo = heinaturbo([1:24,26:end],:);

lambda_step = 5;

data.ydata = heinaturbo(1,1:lambda_step:30);
data.ydata = (data.ydata / max(data.ydata))';
data.xdata = (1:2)'; % Rivivektori

%

opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
opts.lambda = opts.lambda(1:lambda_step:30,:); %mikrometri
opts.D = linspace(0.0001,30,160);
opts.m_yeast = 1.4; % * opts.tsize;
opts.m_water = 1.331;
angle = asin(0.22);
opts.theta_s = angle;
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
model.nbatch = 1;
model.modelfun = @modelfun;
%model.priorfun = priorfun(theta) % priorfun(par,pri_mu,pri_sig)


%PARAMS
%{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
    %opts.NW = theta(1);
    %opts.muW = theta(2);
    %opts.sigmaW = theta(3);
    %opts.Dmu = log(theta(4));
    %opts.Dsigma = theta(5);
params = {
    {'NW', 0.5, 0, 1};
    {'mu', 2, 0, 4};
    {'sigma', 0.2, 0, 1};
    {'muW', 1.5, 0, 3};
    {'sigmaW', 0.8, 0, 2};
    %{'baseline', 0, -1, 1, 0, 0.2}

};

% OPTIONS
options.updatesigma = 1;
options.nsimu      = 100;
options.qcov       =  diag([0.1^2; 0.1^2; 0.1^2; 0.1^2; 0.1^2]);
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 40;
%
% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);



%
mean_chain = mean(chain);

opts.NW = mean_chain(1);
opts.Dmu = log(mean_chain(2));
opts.Dsigma = mean_chain(3);
opts.muW = mean_chain(4);
opts.sigmaW = mean_chain(5);
opts.D = linspace(0.0001,30,200);
I = totalintensity_fun(opts);
figure;
plot(data.xdata, data.ydata,'b--')
hold on
plot(data.xdata, I, 'y.-')
%%
clc
step = 30;
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'acf')
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'hist', 100, 'lognor')

out=mcmcpred(results,chain(options.burnintime:step:options.nsimu,:), s2chain(options.burnintime:step:end,:), data, @modelfun);
figure; subplot(1,2,1); hold on;
mcmcpredplot(out, data)
C = chain(options.burnintime:step:end,:);

ssq = zeros(size(C,1),1);

for i = 1:size(C,1)
    % mcmcssfun(par,data,local,modelfun)
    ssq(i) = mcmcssfun(C(i,:), data, [0, 0, 0, 0, 0], @modelfun);
end

[~, idx] = min(ssq);
map = C(idx,:);


%%
opts.NW = map(1);
opts.Dmu = log(map(2));
opts.Dsigma = map(3);
opts.muW = map(4);
opts.sigma = map(5);

I = totalintensity_fun(opts);

plot(data.ydata,'b--')
hold on
plot(I, 'y.-')