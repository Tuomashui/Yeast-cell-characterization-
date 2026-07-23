clc
close all
clearvars
%
includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );

heinaturbo = load("DATA\heinakuu25Turbot.mat");
A = heinaturbo.heinaturboABS(1:100:end,:);

lambdastep = 1;
A = A([1:24,26:33,35:end],1:lambdastep:end);
A = A(:, :);
%A = normalize(A,1);
data.ydata = A(:,:);
data.xdata = (1:1)'; % Rivivektori

lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:lambdastep:end,:); %mikrometri
opts.t = data.xdata;
opts.Dmu = 2;
opts.Dsigma = 0.15;
opts.angle = linspace(0.2, pi/6, 500);
opts.lambda = 0.5149;
opts.D = linspace(5,100,500);

wvl = length(lambda);
data.ydata = [lambda, data.ydata'];
data.Intensity = zeros(0,0);

I = mie_fun(opts);
data.mie = I';

[Intensity, D, N] = integral_fun(data, opts);

imagesc(opts.D', opts.angle, data.mie')


%%
clc
clearvars
close all
opts.Dmu = 2;
opts.Dsigma = 0.15;
opts.angle = linspace(0, pi/6, 200);
lambda = [0.403, 0.5149, 0.656];
opts.D = 8;

%wvl = length(lambda);
%data.ydata = [lambda, data.ydata'];
data.Intensity = zeros(0,0);
figure; hold on; grid on;
for i = 1:3
opts.lambda = lambda(i);
I = mie_fun(opts);
plot(opts.angle, I)
end
legend('0.403', '0.5149', '0.656')