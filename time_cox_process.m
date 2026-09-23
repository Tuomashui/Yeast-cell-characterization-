clc
close all
clearvars
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders1 = genpath('functions'); % kaikki alikansiot
addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
paleale = load("DATA\2026\laimennusPaleale.mat");
mie = load("DATA\2026\Q_sca.mat");
Q_sca = mie.Q_sca(:,1:250);
D = linspace(0.1, 5, size(Q_sca,2));
A = heinaturbo.heinaturboABS(1:10:end,:);
%palealedata = paleale.laimennusPALEALE_Absorbance__0__19_04_21_727;
lambda = linspace(0.956, 1.702, 128)';  %mikrometri

A = A - min(A(:));
A = A(1:60:end,:);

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
ALL_b = zeros(tn, 1);
ALL_N = zeros(tn,size(Q_sca,2));
ALL_numerror = zeros(tn, 1);
for j = 1:length(data.xdata)
    model = struct();
    data.xdata = (1:1)'; % Rivivektori
    data.ydata = A(j,:);
    data.ydata = [lambda, data.ydata'];
    data.mie = Q_sca;
    data.D = D;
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
        {'sigma', 0.1,  0.1, 1};
        {'I0', 0.5,  0.01, 1};
        {'b', 1,  0, 2};
    };
    
    options.qcov = diag([
        0.05^2;     % mu
        0.05^2;     % sigma
        0.05^2;     % I0
        0.05^2;     % b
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
    ALL_mu(j,:) = exp(meanC(1));
    ALL_sigma(j,:) = meanC(2);
    ALL_I0(j,:) = meanC(3);
    ALL_b(j,:) = meanC(4);
    ALL_I(j,:) = model;
    ALL_numerror(j,:) = numerror;
end
%%
close all; clc;
figure; hold on; grid on;
plot(ALL_mu); plot(ALL_sigma); plot(ALL_numerror); plot(ALL_I0, '--'); plot(ALL_b, '--o');
legend('\mu', '\sigma', 'Integral numerical error','I_0', 'baseline');
figure; mesh(data.D, 1:tn, ALL_N); xlabel('Cell diameter'); ylabel('Time');
figure; mesh(lambda, 1:tn, ALL_I); hold on; mesh(lambda, 1:tn,A); legend('Mie-scattering', 'Data')