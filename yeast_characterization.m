clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );
    includeFolders1 = genpath('functions'); % kaikki alikansiot
    addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
A = heinaturbo.heinaturboABS(1:100:end,:);



lambda_step = 10;
A = A([1:24,26:33,35:end],1:lambda_step:end);
A = A([1, 50, 125, 175, 225], :);
A = normalize(A,1);


data.ydata = A(:,:);
data.xdata = (1:5)'; % Rivivektori

opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
opts.lambda = opts.lambda(1:lambda_step:end,:); %mikrometri
data.ydata = [opts.lambda, data.ydata'];
opts.t = data.xdata;

opts.m_water = 1.331;
opts.m_yeast = 1.4;
angle = asin(0.22);
opts.theta_s = angle;

opts.m_yeast = 1.4;


opts.sigmaW = 1;
opts.D = linspace(0.0001,35,300);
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
model.nbatch = 1;
model.ssfun = @ssfun_matern;
%model.priorfun = @priorfun_matern; % priorfun(par,pri_mu,pri_sig)


%PARAMS
%{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
    %opts.NW = theta(1);
    %opts.muW = theta(2);
    %opts.sigmaW = theta(3);
    %opts.Dmu = log(theta(4));
    %opts.Dsigma = theta(5);
params = {
    {'mu0',   2,   0, 5,  2,   0.5};
    {'k', 0.05, 0, 0.4, 0.1, 0.2}
    {'sigma',0.2, 0, 1,   0.3, 0.1};
};

options.qcov = diag([
    0.08^2;    % mu
    0.05^2;   % k
    0.05^2    % sigma
]);


% OPTIONS
options.updatesigma = 0;
options.nsimu      = 8000;
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 3500;
%
% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);

%%
clc
close all
step = options.burnintime / 10;
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'acf')
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'hist', 100, 'lognor')

out=mcmcpred(results,chain(options.burnintime:step:options.nsimu,:), s2chain(options.burnintime:step:end,:), data, @modelfun);
figure; subplot(1,2,1); hold on;
mcmcpredplot(out, data)

C = chain(options.burnintime:step:end,:);

%
meanC = mean(C);
mu_t = meanC(1)+meanC(2)*opts.t;
opts.Dsigma = meanC(3);
% Data
Y = data.ydata(:,2:end);          % (lambda x time)
x = data.ydata(:,1);
Nt = size(Y,2);

figure


for t = 1:Nt

    % Päivitä parametrit ajanhetkelle t tarvittaessa
    opts.Dmu = mu_t(t);

    % Mie
    [I, numericalerror] = totalintensity_fun(opts);
    I = I(:);

    % Data
    y = Y(:,t);

    % Residuaali
    residual = y - I;

    % GP residuaalille
    [gp_residual, ~] = GP_fun_ss(residual, x);
    gp_residual = gp_residual(:);

    % Mie + GP
    I_gp = I + gp_residual;

    % Piirrä
    subplot(1,2,1); hold on; grid on;
    plot(x, y, 'y.-')
    plot(x, I, 'r-')
    subplot(1,2,2); hold on; grid on;
    plot(x, I_gp, 'b-')

end

grid on
xlabel('Wavelength')
ylabel('Intensity')
legend