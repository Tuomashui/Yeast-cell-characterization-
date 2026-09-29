clc
close all
clearvars
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders1 = genpath('functions'); % kaikki alikansiot
addpath( includeFolders1 );
%heinaturbo = load("DATA\heinakuu25Turbot.mat");
%paleale = load("DATA\2026\laimennusPaleale.mat");
maito = load("DATA\2026\maitolaimennus");
Q_sca = load("DATA\2026\Q_sca500.mat");

%maitolaimenee = maito.maitolaimennus(1:5:304,:);
vesisamenee = maito.maitolaimennus(325:100:end,:);
Q_sca = Q_sca.Q_sca(:,:);
D = linspace(1, 200, size(Q_sca,2));
A = vesisamenee;
A = A - min(min(A));
%palealedata = paleale.laimennusPALEALE_Absorbance__0__19_04_21_727;
lambda = linspace(0.956, 1.696, 128)';  %mikrometri

%%

opts = struct();
options = struct();
data = struct();
data.xdata = (1:size(A,1))'; % Rivivektori
tn = length(data.xdata);
wvln = length(lambda);

ALL_mu1 = zeros(tn,1);
ALL_mu2 = zeros(tn,1);
ALL_I0 = zeros(tn,1);
ALL_C = zeros(tn,1);
ALL_sigma1 = zeros(tn,1);
ALL_sigma2 = zeros(tn,1);
ALL_I = zeros(tn,wvln);
ALL_N = zeros(tn,size(Q_sca,2));
ALL_numerror = zeros(tn, 1);

for j = 1:length(data.xdata)
    model = struct();    
    data = struct();
    data.xdata = 1;
    data.ydata = [lambda, A(j,:)'];
    data.mie   = Q_sca;
    data.D     = D;
    %data.mie = normalize(data.mie,1,"zscore");
    % MODEL
    model.ssfun = @mie_ssfun;    %-2*log(likelihood) function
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
        {'mu1',   1, 0, 500};
        {'mu2', 1, 0, 500};
        {'I0', 1, 0, 1000};
        {'C', 0.5, 0, 1};
        {'sigma1',   0.2, 0, 1};
        {'sigma2',   0.2, 0, 1};
    };
    
    options.qcov = diag([
        0.08^2;     % mu1
        0.08^2;     % mu2
        0.05^2;     % I0
        0.05^2;     % C
        0.01^2;     % sigma1
        0.01^2;     % sigma2
    ]);
    
    % OPTIONS
    options.updatesigma = 0;
    options.nsimu      = 15000;
    options.method     = 'am';
    options.verbosity  = 0;
    options.burnintime = 3500;
    options.waitbar = 0;
    % RUN MCMC
    [results, chain, s2chain] = mcmcrun(model, data, params, options);
    step = 100;
    C = chain(options.burnintime:step:end, :);
    meanC = median(C);
    disp(num2str(meanC))
    [Intensity, N, numerror] = integral_fun(data, meanC);
    ALL_N(j,:) = N;
    ALL_mu1(j,:) = meanC(1);
    ALL_mu2(j,:) = meanC(2);
    ALL_I0(j,:) = meanC(3);
    ALL_C(j,:) = meanC(4);
    ALL_sigma1(j,:) = meanC(5);
    ALL_sigma2(j,:) = meanC(6);
    ALL_I(j,:) = Intensity;
    ALL_numerror(j,:) = numerror;
end
%%
close all;
figure; hold on; grid on;
plot(ALL_mu1); plot(ALL_mu2); plot(ALL_numerror); plot(ALL_C)
legend('\mu', '\sigma', 'Integral numerical error', 'concentration');
figure; mesh(data.D, 1:tn, ALL_N); xlabel('Cell diameter'); ylabel('Time');
figure; mesh(lambda, 1:tn, ALL_I); hold on; mesh(lambda, 1:tn, A); legend('Mie-scattering', 'Data')