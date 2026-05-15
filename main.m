clc
close all
clearvars

Y = load('DATA\Ydata.mat');
Y = Y.Y;
Y = GP_fun(Y);
%Y = normalize(Y,1,"zscore");
% s_ref1 = load('alc_ref21.mat');
% s_ref1 = s_ref1.alcohol_21(24:end,2);
% yeastwater = load("yeast_water.mat");
% yeastwater = yeastwater.yeast_water();
% s_ref2 = yeastwater;
t = linspace(0,100,size(Y,1))';  % T x 1
[coeff, score, latent] = pca(Y);
%size(score(:,1))
%size(coeff(:,1)')
pc1 = score(:,1) * coeff(:,1)';

Y = pc1(245, :);

%%
tic
nsimu = 100;
burn  = 3;
npar  = 4;   %[mu sigma 
% %scale noise baseline]
chain = zeros(nsimu,npar);
acc   = zeros(nsimu,1);

%     theta_s = theta(1); %0.0142475696 degree
%    C_mu = theta(2); % log(5) cell average
%    C_sigma = theta(3) %0.3; % cell variance
%    baseline = theta(4);
chain(1,:) = [log(0.001), log(2), log(1), 0];


% Ehdotuskovarianssi
qcov = diag([ ...
    0.08^2, ... %
    0.08^2, ... %
    0.08^2, ... % 
    0.08^2, ... % 
    %0.08^2, ... % 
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


theta = exp(chain(:,1));        m_theta = median(theta);
C_mu = exp(chain(:,2));         m_mu = median(C_mu);
C_sigma = exp(chain(:,3));      m_sigma= median(C_sigma);
baseline = exp(chain(:,4));     m_baseline = median(baseline);
%lambda = exp(chain(:,4));     m_lambda = median(lambda);
% angle and wavelength
theta_s = linspace(0, m_theta, 128);
lambda = 1;
% Cell distribution
D = linspace(1,20,128); % diameter
r = D/2;
N = lognpdf(D, m_mu, m_sigma);
N = N ./ trapz(D, N);

x_vec = 2*pi*r ./ lambda;
I = zeros(1,128);
for i = 1:size(theta_s,2)
    thetai = theta_s(:,i);
    % Mie
    [an, bn] = mie_ab(x_vec);
    [i1, i2] = mieIntensity(thetai, an, bn); % eivät olleet ihan triviaaleja funktioita 
    I_mie = 0.5 * (i1 + i2);
    I_weighted = N .* I_mie;
    I_total = trapz(D, I_weighted);
    I(i) = I_total; % tallentaa jokaisen integraalin arvon omaan listaan
end

%%
Yhat = I + m_baseline;
plot(Yhat')
hold on; plot(Y, 'r--');

%% Functions

function ll = loglikelihood(theta, Y, score)
    % theta = [mu sigma scale noise baseline]
    theta_s = linspace(0, exp(theta(1)), 128); %0.0142475696 degree
    C_mu = exp(theta(2)); % log(5) cell average
    C_sigma = exp(theta(3)); %0.3; % cell variance
    baseline = theta(4);
    lambda = 1;
    D = linspace(1,20,128); % diameter
    r = D/2;
    N = lognpdf(D, C_mu, C_sigma);
    N = N ./ trapz(D, N);
    x_vec = 2*pi*r ./ lambda;
    I = zeros(1,128);
    for i = 1:size(theta_s,2)
        thetai = theta_s(:,i);
        % Mie
        [an, bn] = mie_ab(x_vec);
        [i1, i2] = mieIntensity(thetai, an, bn); % eivät olleet ihan triviaaleja funktioita 
        I_mie = 0.5 * (i1 + i2);
        I_weighted = N .* I_mie;
        I_total = trapz(D, I_weighted);
        I(i) = I_total; % tallentaa jokaisen integraalin arvon omaan listaan
    end
    %size(I')
    %size(score(:,1))
    Yhat = I + baseline;
    E = Y - Yhat;
   
    ll = -0.5 * sum(E.^2) / C_sigma^2 ...
         - N * log(C_sigma) ...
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


