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
mieangledata = load("DATA\mieangle.mat");

%
lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri, tähän ei saa koskea

lambdastep = 1;
lambda = lambda_vec(1:lambdastep:end,:); %mikrometri
A = A([1:24,26:33,35:end],1:lambdastep:end);
A = A(:, :);
data.ydata = A(:,:);
data.xdata = (1:1)'; % Rivivektori
data.ydata = [lambda, data.ydata'];

opts.t = 1; %data.xdata;
opts.Dmu = 2;
opts.Dsigma = 0.1;
opts.angle = asin(0.22); %linspace(0, asin(0.22), 150);
opts.myeast = 1.4;
opts.D = linspace(0.0001, 50, 300);
wvl = length(lambda);
data.mie = zeros(0,0);
data.Intensity = zeros(0,0);

for i = 1:wvl
    opts.lambda = lambda(i);
    mie = miefun(opts);
    data.mie(i,:) = mie;
end

%%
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