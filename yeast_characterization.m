clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );
includeFolders1 = genpath('functions'); % kaikki alikansiot
addpath( includeFolders1 );
heinaturbo = load("DATA\heinakuu25Turbot.mat");
A = heinaturbo.heinaturboABS(1:100:end,:);
%A = A + abs(min(A(:)));


lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:128,:); %mikrometri
wvl = length(lambda);
r = linspace(0.1, 20, 600);

Q_ext = zeros(1,1);

for i = 1:wvl
    tic
    for j = 1:600
        mie = miefun(lambda(i), r(j));
        Q_ext(i,j) = mie;
    end
    toc
end
%%
mesh(lambda,r,Q_ext')