clc
close all
clearvars
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders1 = genpath('functions'); % kaikki alikansiot
addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
paleale = load("DATA\2026\laimennusPaleale.mat");
mie = load("DATA\2026\MieScatter.mat");
Q_ext = mie.Q_ext_r20_128wvl;
%A = heinaturbo.heinaturboABS(1:100:end,:);
palealedata = paleale.laimennusPALEALE_Absorbance__0__19_04_21_727;
lambdastep = 1;
lambda_vec = linspace(0.956, 1.702, 128)';  %mikrometri
lambda = lambda_vec(1:lambdastep:end,:);    %mikrometri

A = normalize(palealedata,1,"range");
A = A(1:5:end,:);
A = GP_fun_t(A);
A = GP_fun_wvl(A);
%A = A - min(A);
A = A(1:10:end,:);

%%

opts = struct();
options = struct();
data = struct();
data.xdata = (1:size(A,1))'; % Rivivektori
tn = length(data.xdata);
wvln = length(lambda);

ALL_mu = zeros(tn,1);
ALL_sigma = zeros(tn,1);
ALL_I = zeros(tn,wvln);
ALL_I0 = zeros(tn, 1);
ALL_N = zeros(tn,600);
ALL_numerror = zeros(tn, 1);
for j = 1:length(data.xdata)
    model = struct();
    data.xdata = (1:1)'; % Rivivektori
    data.ydata = A(j,:);
    data.lambdastep = 1;
    data.ydata = [lambda, data.ydata'];
    data.mie = Q_ext;
    data.r = linspace(0.1, 20, 600);
    %data.mie = normalize(data.mie,1,"zscore");
    % MODEL
    %    model.ssfun    -2*log(likelihood) function
    %    model.priorfun -2*log(prior) prior function
    %    model.sigma2   initial error variance
    %    model.N        total number of observations
    %    model.S20      prior for sigma2
    %    model.N0       prior accuracy for S20
    %    model.nbatch   number of datasets
    %model.sigma2 = 1;
    %model.S20 = 1;
    %model.N0 = 1;
    %model.N = length(data.ydata);
    %model.nbatch = 1;
    model.modelfun = @modelfun;
    %model.ssfun = @ssfun_matern;
    %model.priorfun = @par_prior; % priorfun(par,pri_mu,pri_sig)
    
    
    %PARAMS
    %{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
    %theta(1) = mu      % keskiarvo
    %theta(2) = sigma    % varianssi

    params = {
        {'mu',   1,  0.1,  15};
        {'sigma', 0.1,  0, 0.5};
        {'Ntotal', 0.5,  0.1, 1};
    };
    
    options.qcov = diag([
        0.05^2;     % mu
        0.05^2;     % sigma
        0.05^2;     % I0
    ]);
    
    % OPTIONS
    options.updatesigma = 0;
    options.nsimu      = 10000;
    options.method     = 'am';
    options.verbosity  = 0;
    options.burnintime = 3500;
    options.waitbar = 0;
    % RUN MCMC
    [results, chain, s2chain] = mcmcrun(model, data, params, options);
    step = 100;
    C = chain(options.burnintime:step:end, :);
    meanC = mean(C);
    disp(num2str(meanC))
    [Intensity, N, numerror] = integral_fun(data, meanC);
    model = Intensity;
    ALL_N(j,:) = N;
    ALL_mu(j,:) = meanC(1);
    ALL_sigma(j,:) = meanC(2);
    ALL_I0(j,:) = meanC(3);
    ALL_I(j,:) = model;
    ALL_numerror(j,:) = numerror;
end
%%
close all; clc;
figure; hold on; grid on;
plot(ALL_mu); plot(ALL_sigma); plot(ALL_numerror);
legend('\mu', '\sigma', 'Integral numerical error');
figure; mesh(data.r, 1:tn, ALL_N); xlabel('Cell diameter'); ylabel('Time');
figure; mesh(lambda_vec, 1:tn, ALL_I); hold on; mesh(lambda_vec, 1:tn,A); legend('Mie-scattering', 'Data')