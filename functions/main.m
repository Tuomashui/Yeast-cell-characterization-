clc
close all
clearvars

Y = load('DATA\Ydata.mat');
Y = Y.Y;
Y = Y(10000,:);

%
nsimu = 1000;
burn  = 10;
npar  = 4;   %[mu sigma 
% %scale noise baseline]
chain = zeros(nsimu,npar);
acc   = zeros(nsimu,1);

    % options.Dresolution = theta(1); % MAX 25
    % options.mu = theta(2);
    % options.sigma = theta(3);
    % I0 = theta(4);
chain(1,:) = [log10(10), log10(10), log10(10), 1];


% Ehdotuskovarianssi
qcov = diag([ ...
    0.5^2, ... %
    0.5^2, ... %
    0.5^2, ... % 
    0.5^2, ... % 
]);
R = chol(qcov);

theta = chain(1,:);
logp  = logposterior(theta, Y);

for i = 2:nsimu
    prop = chain(i-1,:) + randn(1,npar)*R;
    logp_new = logposterior(prop, Y);

    if log(rand) < logp_new - logp
        chain(i,:) = prop;
        logp = logp_new;
        acc(i) = 1;
    else
        chain(i,:) = chain(i-1,:);
    end
    % Adaptiivinen ehdotus kovarianssi
    if i > 100
        qcov = cov(chain(1:i,:)) + eye(npar)*1e-6;
        R = chol(qcov)*0.3;
    end
end
% burn-in remove
chain = chain(burn:end,:);
acc_rate = mean(acc(burn:end));
fprintf('AMH accept ratio: %.1f %%\n',100*acc_rate)


med_chain = median(chain);
options.lambda = linspace(0.95, 1.7, 128);
options.Dresolution = med_chain(:,1);
options.mu = med_chain(:,2);
options.sigma = med_chain(:,3);
I0 = med_chain(:,4);
options.theta_s = pi/3;
itot = totalintensity_fun(options);
Absorbance = -log(itot./I0);
figure; hold on; grid on;
plot(options.lambda, Absorbance)
plot(options.lambda, Y)
%%
plot(chain)


%% Functions

function ll = loglikelihood(theta, Y)
    E = ssfun(theta, Y);
    N = numel(E);
    sigma = 0.5;
    ll = -0.5 * sum(E.^2) / sigma^2 ...
         - N * log(sigma) ...
         - N/2 * log(2*pi);
end

% the prior
function lp = logprior(theta)
    logk1 = theta(1);  b1 = theta(2);
    logk2 = theta(3);  b2 = theta(4);

    lp = 0;
    % k ~ lognormal
    lp = lp - 0.5*(logk1/0.05)^2;
    lp = lp - 0.5*(logk2/0.05)^2;
    % offsetit
    lp = lp - 0.5*(b1/0.05)^2;
    lp = lp - 0.5*(b2/0.05)^2;
end

function lp = logposterior(theta, Y)
    lp = loglikelihood(theta, Y) + logprior(theta);
end


function [ss] = ssfun(theta, data)
    theta = exp(theta); 
    theta(4) = log(theta(4));
    y = data;
    options.lambda = linspace(0.95,1.7,128);
    options.Dresolution = theta(1); % MAX 25
    options.mu = theta(2);
    options.sigma = theta(3);
    I0 = theta(4);
    options.theta_s = pi/3; %linspace(0.05,pi+0.05,100); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
    itot = totalintensity_fun(options);
    Absorbance = -log10(itot./I0);
    model_y = Absorbance;
   
    ss = sum((y - model_y).^2);
end