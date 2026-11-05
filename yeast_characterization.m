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


lambda = linspace(0.956, 1.696, 128)'; %mikrometri
wvl = length(lambda);
radius = linspace(1, 50, 100);
r = length(radius);

Q_ext = zeros(wvl,r);
Q_sca = zeros(wvl,r);

parfor k = 1:wvl*r
    [i,j] = ind2sub([wvl,r],k);
    [Q_sca_vec(k), Q_ext_vec(k)] = miefun(lambda(i),radius(j));
end

Q_sca = reshape(Q_sca_vec,[wvl,r]);
Q_ext = reshape(Q_ext_vec,[wvl,r]);

%%
close all; clearvars; clc;
radius = linspace(10, 15, 10);
r = length(radius);
interference = zeros(r, 350);
for i = 1:r
    [scatter, ext, interference_var] = miefun(0.4, radius(i));
    interference(i,:) = interference_var;
end
imagesc(interference)