clc;
close all;
clearvars;

Q_sca = load("DATA\2026\Q_sca200_0_plus_maxangle.mat");

maxD = 200;
numD = maxD;
Q_sca = Q_sca.Q_sca(:, 1:numD) / maxD;
D = linspace(1,maxD,numD);
wvl = linspace(0.956, 1.696, 128);
sigma = 0.5;

I = zeros(numD,128);
N_all = zeros(100, numD);

for i = 1:numD
    N = lognpdf(D,log(D(i)) + sigma^2,sigma);
    N_max = N ./ max(N,[],2);
    N_all(i,:) = N_max;
    mie = Q_sca .* N_max;
    I(i,:) = trapz(D, mie,2);
end

mesh(wvl,D, I(:,:)); title('cell scattering 1-200\mum'); xlabel('Wavelengths \mum'); ylabel('Diameter \mum');
figure
mesh(D, D, N_all); title('Cell distribution 1-200\mum'); xlabel('Diameter \mu'); ylabel('kai t vähän niiku')
% SUCCESS

%%