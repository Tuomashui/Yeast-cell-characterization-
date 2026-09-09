clc
close all
clearvars


% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders1 = genpath('functions'); % kaikki alikansiot
addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
paleale = load("DATA\2026\laimennusPaleale.mat");
miedata_angle = load("mieanglemat.mat");
%A = heinaturbo.heinaturboABS(1:100:end,:);
palealedata = paleale.laimennusPALEALE_Absorbance__0__19_04_21_727;
lambdastep = 1;
lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:lambdastep:end,:); %mikrometri

A = normalize(palealedata,1,"range");
A = A(1:5:end,:);
A = GP_fun_wvl(A);
A = GP_fun_t(A);
A = A - min(A);
A = A(1:10:end,:);

%%
%

opts = struct();
options = struct();
data = struct();
data.xdata = (1:size(A,1))'; % Rivivektori


ALL_mu = zeros(0,0);
ALL_sigma = zeros(0,0);
ALL_I = zeros(0,0);
ALL_N = zeros(0,0);
All_k = zeros(0,0);
for j = 1:length(data.xdata)
    model = struct();
    data.xdata = (1:1)'; % Rivivektori
    data.ydata = A(j,:);
    data.lambdastep = 1;
    opts.D = linspace(0.0001, 50, 300);
    wvl = length(lambda);
    data.ydata = [lambda, data.ydata'];
    data.mie = miedata_angle.data.mie;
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
    %theta(1) = D0      % alkukoko
    %theta(2) = Dmax    % maksimikoko
    %theta(3) = k       % kasvunopeus
    %theta(4) = nu      % muotoparametri
    params = {
        {'mu',   1,  0.1,  15};
        {'sigma', 0.1,  0, 1};
        {'k',    0.5, 0.01, 1};
        %{'b',    0.05, 0.00, 0.5, 0.05, 0.05};
        %{'nu',   1.0,  0.2,  5.0, 1.0, 0.5};
        %{'a',    0.1, 0.01, 0.5, 0.30, 0.2};
    };
    
    options.qcov = diag([
        0.05^2;     % mu
        0.05^2;     % A
        0.05^2      % k
        %0.05^2    % B
        %0.05^2    % alpha
        %0.05^2    % baseline
    ]);
    
    
    % OPTIONS
    options.updatesigma = 0;
    options.nsimu      = 20000;
    options.method     = 'am';
    options.verbosity  = 0;
    options.burnintime = 6500;
    options.waitbar = 0;
    % RUN MCMC
    [results, chain, s2chain] = mcmcrun(model, data, params, options);
    step = 100;
    C = chain(options.burnintime:step:end,:);
    meanC = mean(C);
    disp(num2str(meanC))
    opts.Dmu = meanC(1); %meanC(2) ./ (1 + ((meanC(2)-meanC(1))/meanC(1)).*exp(-meanC(3).*opts.t));
    opts.Dsigma = meanC(2);
    opts.k = meanC(3);
    [Intensity, D, N, numerror] = integral_fun(data, opts);
    model = Intensity;
    ALL_N(j,:) = N;
    ALL_mu(j,:) = meanC(1);
    ALL_sigma(j,:) = meanC(2);
    ALL_I(j,:) = model;
    All_k(j,:) = opts.k;
end

figure; hold on; grid on;
plot(ALL_mu); plot(ALL_sigma), plot(All_k);
legend('mu', 'sigma', 'k')