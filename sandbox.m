clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );


options.lambda = 1:0.05:1.55; %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.mu = 0.4;
options.sigma = 0.1;
options.theta_s = linspace(0.1, pi/4, 150);

tic
[I_mie, D, N] = totalintensity_fun(options);
toc
%
figure; hold on; grid on;
subplot(1,2,1)
plot(options.theta_s, I_mie); title('itot')
subplot(1,2,2)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)') ; title('Cell size distribution')


%%
options.lambda = 1.15; %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.sigma = 0.1;
options.theta_s = linspace(0.1, pi/4, 100);
for i = 1:5
    hold on
    options.mu = 0.25*i;
    [I_mie, D, N] = totalintensity_fun(options);
    plot(options.theta_s, I_mie); title('Intensity')
end
legend('1','2', '3','4','5')
%%
clc
options.lambda = 1.15; %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.mu = 0.8;
options.theta_s = linspace(0.1, pi/4, 100);
tic 
for i = 1:5
    hold on
    options.sigma = 0.1*i;
    [I_mie, D, N] = totalintensity_fun(options);
    plot(options.theta_s, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc
%%
clc
options.lambda = 1:0.005:1.5; %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.sigma = 0.1;
options.theta_s = pi/6;
tic 
for i = 1:5
    hold on
    options.mu = 0.25*i;
    [I_mie, D, N] = totalintensity_fun(options);
    plot(options.lambda, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc

%%
clc
options.lambda = 1:0.01:1.5; %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.mu = 0.8;
options.theta_s = pi/8;
tic 
for i = 1:5
    hold on
    options.sigma = 0.1*i;
    [I_mie, D, N] = totalintensity_fun(options);
    plot(options.lambda, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc
%%
clc
options.lambda = linspace(0.955, 1.7,300); %mikrometri
options.Dmin = 0.01;
options.Dresolution = 1; %mikrometri
options.Dmax = 15;
options.mu = 0.8;
options.sigma = 0.2;
options.theta_s = linspace(0.05, pi/2,300);
tic
[I_mie, D, N] = totalintensity_fun(options);
toc
%%
mesh(options.theta_s, options.lambda, log(I_mie))
%%
clc
close all

options.lambda =linspace(0.9, 1.7, 25); %mikrometri
options.Dmin = 0.01;
options.Dresolution = 0.01; %mikrometri

options.sigma = 0.5;
options.mu = 3;
options.theta_s = 2*pi;

for i = 1:2:20
    tic
    options.Dmax = 2 + i*0.5;
    options.mu = options.Dmax / (2 + i*0.2);
    [I_mie, D, N] = totalintensity_fun(options);
    plot(options.lambda, I_mie); title('Intensity'); hold on
    toc
end
