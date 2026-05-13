clc
close all
clearvars

Y = load('DATA\turbo_kilju_täysi.mat');
Y = Y.data{10:500:50000, 2:end};  % T x P the original big data
%Y = GP_fun(Y);
Y = normalize(Y,1,"zscore");
% s_ref1 = load('alc_ref21.mat');
% s_ref1 = s_ref1.alcohol_21(24:end,2);
% yeastwater = load("yeast_water.mat");
% yeastwater = yeastwater.yeast_water();
% s_ref2 = yeastwater;
t = linspace(0,100,size(Y,1))';  % T x 1
[coeff, score, latent] = pca(Y);
pc1 = score(:,1) * coeff(:,1)';

Y = pc1;

%%
tic
nsimu = 100;
burn  = 10;
npar  = 3;   %[mu sigma 
%           %scale noise baseline]
chain = zeros(nsimu,npar);
acc   = zeros(nsimu,1);


chain(1,:) = []
    %, log(0.4), log(0.7)];


% Ehdotuskovarianssi
qcov = diag([ ...
    0.05^2, ... %
    0.05^2, ... %
    0.05^2, ... % 
    %0.05^2, ... % 
    %0.05^2, ... % 
]);
R = chol(qcov);

theta = chain(1,:);
logp  = logposterior(theta, Y, score);

for i = 2:nsimu
    prop = chain(i-1,:) + randn(1,npar)*R;
    logp_new = logposterior(prop, Y, score);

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
        R = chol(qcov)*0.8;
    end
end
toc
% burn-in remove
chain = chain(burn:end,:);
acc_rate = mean(acc(burn:end));
fprintf('AMH accept ratio: %.1f %%\n',100*acc_rate)

    
mu       = exp(chain(:,1));
sigma    = exp(chain(:,2));
scale    = exp(chain(:,3));
sigma_n  = exp(chain(:,4));
baseline = exp(chain(:,5));
lambda = linspace(900, 1700, size(Y,2));  % NIR spektri

m = 1.41;   % refractive index (yeast)
m_mu       = median(mu);
m_sigma    = median(sigma);
m_scale    = median(scale);
m_sigma_n  = median(sigma_n);
m_baseline = median(baseline);
% --- size distribution ---
D = linspace(0.01,6,size(Y,2));
r = D/2;
disp('haloo')
N = lognpdf(D,m_mu,m_sigma);
N = N ./ trapz(D,N);

% --- forward model over wavelength ---
theta_s = pi/4;   % fixed detection geometry (NIR detector)

I_tot = zeros(1, length(lambda));

% size parameter kaikille D-arvoille kerralla
x_vec = 2*pi*r ./ lambda;
% Mie-kertoimet yhdelle koolle
[an, bn] = mie_ab(m, x_vec);
% sironta yhdelle koolle
[I1, I2] = mieIntensity(theta_s, an, bn);
% polarisoimaton intensiteetti
I_scatter = 0.5 * (I1 + I2);
% painotus kokojakaumalla
I_lambda = N * I_scatter;
% --- forward model output ---
Yhat = m_baseline + m_scale * I_lambda.*Y.*score(:,1);

%% Functions

function ll = loglikelihood(theta, Y, score)

    % theta = [mu sigma scale noise baseline]
    scale    = exp(theta(1));
    sigma_n  = exp(theta(2));
    baseline = exp(theta(3));
    

    % Parametrit
    lambda = 1;
    
    theta_s = 2/pi;
    D = linspace(1,20,1280);
    r = D/2;
    mu = log(5);
    sigma = 0.3;
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    N = lognpdf(D, mu, sigma);
    N = N ./ trapz(D, N);
    
    % size param
    x_vec = 2*pi*r ./ lambda;
    
    % Mie
    [an, bn] = mie_ab(x_vec);
    [i1, i2] = mieIntensity(theta_s, an, bn);
    
    I_mie = 0.5 * (i1 + i2);
    I_weighted = N .* I_mie;
    I_total = trapz(D, I_weighted);


    E = Y - Yhat;
   
    ll = -0.5 * sum(E.^2) / sigma_n^2 ...
         - N * log(sigma_n) ...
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

function lp = logposterior(theta, Y, score)
    lp = loglikelihood(theta, Y, score) + logprior(theta);
end


