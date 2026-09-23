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


lambda = linspace(0.956, 1.702, 128)'; %mikrometri
wvl = length(lambda);
Diameter = linspace(0.001, 5, 300);
D = length(Diameter);

Q_ext = zeros(wvl,D);
Q_sca = zeros(wvl,D);

parfor k = 1:wvl*D

    [i,j] = ind2sub([wvl,D],k);

    [Q_sca_vec(k), Q_ext_vec(k)] = miefun(lambda(i),Diameter(j));

end

Q_sca = reshape(Q_sca_vec,[wvl,D]);
Q_ext = reshape(Q_ext_vec,[wvl,D]);

%%

close all; clearvars; clc;
Diameter = linspace(10, 15, 10);
D = length(Diameter);
interference = zeros(D, 350);
for i = 1:D
    [scatter, ext, interference_var] = miefun(0.4, Diameter(i));
    interference(i,:) = interference_var;
end
imagesc(interference)