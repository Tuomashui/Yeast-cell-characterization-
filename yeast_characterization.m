clc
close all
clearvars

% tässä nyt vaan esimerkki, jos lähdetään jotenkin näin rakentaa
    includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
    addpath( includeFolders );


% Parametrit
% jos tämä on kulma radiaaneina, niin 2pi on koko pallon ympäri tms, ehkä
% pelkkä pi riittäisi, koska interferenssikuvio taitaa olla symmetrinen
% tuossa kun on tarpeeksi "sample" pisteitä niin tulee ihan nätti käppyrä

theta_s = linspace(0, pi, 2*1024); %linspace(0, pi/32, 128); % 956nm - 1200nm testinä
lambda = 5;
itot = zeros(1,128);
D = linspace(1,15,128);
r = D/2;
mu = log(5);
sigma = 0.3;
N = lognpdf(D, mu, sigma);
N = N ./ trapz(D, N);
%%%%%%%%%%%%%%%%%%%%%%%%%%
% size param
x_vec = 2*pi*r / lambda;
k = 2*pi / lambda;
for i = 1:size(theta_s,2)
    theta = theta_s(:,i);
    % Mie
    [an, bn] = mie_ab(x_vec);
    [i1, i2] = mieIntensity(theta, an, bn); % eivät olleet ihan triviaaleja funktioita 
    I_mie = (i1 + i2) / 2*k^2;
    I_weighted = N .* I_mie;
    I_total = trapz(D, I_weighted);
    itot(i) = I_total; % tallentaa jokaisen integraalin arvon omaan listaan
end
plot(theta_s, itot, 'LineWidth',2)
title('Total intensity')
xlabel('angle')
ylabel('Intensity')


fprintf('Total intensity = %g\n', I_total);
figure; hold on; grid on;
subplot(1,3,1)
plot(D, N, 'LineWidth',2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')
subplot(1,3,2)
plot(D, I_weighted, 'LineWidth',2)
xlabel('Diameter (\mum)')
ylabel('Weighted scattering')
title('Cell size distribution')


%%
Y = load('DATA\Ydata.mat');
Y = Y.Y;
Y = GP_fun(Y);

t = linspace(0,100,size(Y,1))';
[coeff, score, latent] = pca(Y);
pc1 = score(:,1) * coeff(:,1)';
Y = pc1(245,:);

% DATA
data.ydata = Y;
data.xdata = t;

% MODEL
model.ssfun    = @ssfun;
model.sigma2 = 0.05;
model.N      = length(Y);

%PARAMS
params = {
    {'par1', 0.5, 0, 1}
};

% OPTIONS
options.nsimu      = 100;
options.qcov       = 0.5;
options.method     = 'mh';
options.verbosity  = 1;
options.burnintime = 10;

% RUN MCMC
[results, chain, s2chain] = mcmcrun(model, data, params, options);