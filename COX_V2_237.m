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

lambdastep = 1;
lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:lambdastep:end,:); %mikrometri

A = A([1:24,26:33,35:end],1:lambdastep:end);
A = A([15, 80],:);
data.xdata = (1:length(A(:,1)))'; % Rivivektori


ALL_mu = zeros(0,0);
ALL_sigma = zeros(0,0);
ALL_I = zeros(0,0);
for j = 1:length(data.xdata)
    model = struct();
    opts = struct();
    options = struct();
    data = struct();
    data.xdata = (1:1)'; % Rivivektori
    data.ydata = A(j,:);
    opts.t = 1; %data.xdata;
    opts.Dmu = 2;
    opts.Dsigma = 0.1;
    angle = linspace(0, asin(0.22), 150); %linspace(0.001, pi/6, 200);
    opts.myeast = 1.4;
    opts.D = linspace(0.0001, 50, 300);
    wvl = length(lambda);
    data.ydata = [lambda, data.ydata'];
    data.mie = zeros(0,0);
    for i = 1:wvl
        opts.lambda = lambda(i);
        mie_angle = zeros(0,0);
        for k = 1:length(angle)
            opts.angle = angle(i);
            mie = miefun(opts);
            mie_angle(k,:) = sum(mie);
        end
        data.mie(i,:) = sum(mie_angle) / length(opts.D);
    end
    %data.mie = normalize(data.mie,1,"zscore");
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
    %model.ssfun = @ssfun_matern;
    %model.priorfun = @priorfun_matern; % priorfun(par,pri_mu,pri_sig)
    
    
    %PARAMS
    %{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
    %theta(1) = D0      % alkukoko
    %theta(2) = Dmax    % maksimikoko
    %theta(3) = k       % kasvunopeus
    %theta(4) = nu      % muotoparametri
    params = {
        {'mu',   1,  0.1,  15};
        {'sigma', 0.1,  0, 1};
        %{'k',    0.10, 0.001, 1.0, 0.10, 0.05};
        %{'b',    0.05, 0.00, 0.5, 0.05, 0.05};
        %{'nu',   1.0,  0.2,  5.0, 1.0, 0.5};
        %{'a',    0.1, 0.01, 0.5, 0.30, 0.2};
    };
    
    options.qcov = diag([
        0.05^2;    % mu
        0.05^2;   % A
        %0.05^2   % sigma0
        %0.05^2    % B
        %0.05^2    % alpha
        %0.05^2    % baseline
    ]);
    
    
    % OPTIONS
    options.updatesigma = 0;
    options.nsimu      = 10000;
    options.method     = 'am';
    options.verbosity  = 1;
    options.burnintime = 3500;
    
    % RUN MCMC
    [results, chain, s2chain] = mcmcrun(model, data, params, options);
    step = 100;
    C = chain(options.burnintime:step:end,:);
    meanC = mean(C);
    disp(num2str(meanC))
    opts.Dmu = meanC(1); %meanC(2) ./ (1 + ((meanC(2)-meanC(1))/meanC(1)).*exp(-meanC(3).*opts.t));
    opts.Dsigma = meanC(2);
    [Intensity, D, N, numerror] = integral_fun(data, opts);
    model = Intensity;
    ALL_mu(j,:) = meanC(1);
    ALL_sigma(j,:) = meanC(2);
    ALL_I(j,:) = model;
end