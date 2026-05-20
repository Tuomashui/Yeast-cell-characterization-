clc
close all
clearvars
Y = load('DATA\Ydata.mat');
Y = Y.Y;
t = linspace(0,100,size(Y,1))';  % T x 1
[coeff, score, latent] = pca(Y);
pc1 = score(:,1) * coeff(:,1)';
A = pc1(1:5:end-10000, 50);
I0 = 1000;
I = I0 * 10.^(-A);

%options.theta_s = options.theta;
options.matrixSize = 100;
options.lambda = 0.5; %  linspace(0.500,1.1,options.matrixSize);
options.D = 20;
options.mu = 2;
options.sigma = 1;
amplitude = 0;
options.theta_s = 0;
[itot, N, D] = totalintensity_fun(options);

figure; hold on; grid on;
subplot(1,3,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')

subplot(1,3,3)
plot(1:options.matrixSize,itot+amplitude, 'LineWidth', 2)
title('Total intensity spectrum')
xlabel('Wavelength index')
ylabel('Intensity')