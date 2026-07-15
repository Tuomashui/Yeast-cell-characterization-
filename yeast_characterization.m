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

data.lambdastep = 2;
A = A([1:24,26:33,35:end],1:data.lambdastep:end);

data.ydata = A(15:2:100, :);
data.xdata = (1:length(data.ydata(:,1)))'; % Rivivektori

lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:data.lambdastep:end,:); %mikrometri
opts.t = data.xdata;

wvl = length(lambda);
data.ydata = [lambda, data.ydata'];

data.mie = zeros(0,0);
for i = 1:wvl
    mie = mie_fun(lambda(i));
    data.mie(i,:) = mie;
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
model.ssfun = @ssfun_matern;
%model.priorfun = @priorfun_matern; % priorfun(par,pri_mu,pri_sig)


%PARAMS
%{'par1',       initial, min, max, pri_mu, pri_sig, targetflag, localflag}
%theta(1) = D0      % alkukoko
%theta(2) = Dmax    % maksimikoko
%theta(3) = k       % kasvunopeus
%theta(4) = nu      % muotoparametri
params = {
    {'D0',   2.0,  0.2,  10,   1.0, 0.3};
    {'Dmax', 8.0,  2.0, 10,   8.0, 1.0};
    {'k',    0.10, 0.001, 1.0, 0.10, 0.05};
    {'b',    0.05, 0.00, 0.5, 0.05, 0.05};
    %{'nu',   1.0,  0.2,  5.0, 1.0, 0.5};
    {'a',    0.1, 0.01, 0.5, 0.30, 0.2};
};

options.qcov = diag([
    0.05^2;    % mu
    0.05^2;   % A
    0.05^2;    % sigma0
    0.05^2    % B
    0.05^2    % alpha
    0.05^2    % baseline
]);


% OPTIONS
options.updatesigma = 0;
options.nsimu      = 10000;
options.method     = 'am';
options.verbosity  = 1;
options.burnintime = 3500;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);

%%
clc
close all
step = 20;
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'acf')
mcmcplot(chain(options.burnintime:step:options.nsimu,:),1:size(params,1),[],'hist', 100, 'normal') % ('normal', 'lognor', or 'kernel')

out=mcmcpred(results,chain(options.burnintime:step:options.nsimu,:), s2chain(options.burnintime:step:end,:), data, @modelfun);
figure; subplot(1,2,1); hold on;
%mcmcpredplot(out, data, data.ydata)

C = chain(options.burnintime:step:end,:);

%
figure;

meanC = mean(C);
disp(num2str(meanC))

opts.Dmu = meanC(2) ./ (1 + ((meanC(2)-meanC(1))/meanC(1)).*exp(-meanC(3).*opts.t));
opts.Dsigma = meanC(5) + meanC(4).*opts.t;

[Intensity, D, N, numerror] = integral_fun(data, opts);
model = Intensity;

Y = data.ydata(:,2:end);      % lambda x time
x = data.ydata(:,1);
Nt = length(opts.t);

% GP-korjattu malli
model_gp = zeros(size(model));
gp_res_all = zeros(0,0);
for t = 1:Nt
    residual = Y(:,t) - model(:,t);
    [gp_residual,~] = GP_fun_ss(residual,x);
    model_gp(:,t) = model(:,t) + gp_residual(:);
    gp_res_all(:,t) = gp_residual;
end


subplot(3,2,1)
mesh(lambda, opts.t, Y')
xlabel('Wavelength')
ylabel('Time')
zlabel('Intensity')
title('Measured data')
view(45,30)

subplot(3,2,2)
mesh(lambda, opts.t, model')
xlabel('Wavelength')
ylabel('Time')
zlabel('Intensity')
title('Mie model')
view(45,30)

subplot(3,2,3)
mesh(lambda, opts.t, model_gp')
xlabel('Wavelength')
ylabel('Time')
zlabel('Intensity')
title('Mie + GP')
view(45,30)


subplot(3,2,4)
mesh(lambda, opts.t, gp_res_all')
xlabel('Wavelength')
ylabel('Time')
zlabel('Intensity')
title('GP residual')
view(45,30)


subplot(3,2,[5,6])
plot(D,N(1:5:end,:))
ylabel('Time')
xlabel('Particle diameter')
zlabel('Density')
title('Particle size distribution')