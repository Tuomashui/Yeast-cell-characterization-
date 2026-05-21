clc
close all
clearvars

%options.theta_s = options.theta;
options.matrixSize = 50;
options.lambda = linspace(1,2,100);
options.D = 20;
options.mu = 2;
options.sigma = 1;
amplitude = 0;
options.theta_s = linspace(0,pi,options.matrixSize);
[itot, N, D] = totalintensity_fun(options);

figure; hold on; grid on;
subplot(1,2,1)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)')
title('Cell size distribution')

subplot(1,2,2)
%plot(1:options.matrixSize,itot+amplitude, 'LineWidth', 2)
title('Total intensity spectrum')
xlabel('Wavelength index')
ylabel('Intensity')

mesh(options.theta_s, options.lambda, itot)