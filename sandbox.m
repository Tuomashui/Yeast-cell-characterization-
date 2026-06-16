clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );
%%

opts.lambda = 1:0.05:1.55; %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.mu = 0.4;
opts.sigma = 0.1;
opts.theta_s = linspace(0.1, pi/4, 150);

tic
[I_mie, D, N] = totalintensity_fun(opts);
toc
%
figure; hold on; grid on;
subplot(1,2,1)
plot(opts.theta_s, I_mie); title('itot')
subplot(1,2,2)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)') ; title('Cell size distribution')


%%
opts.lambda = 1.15; %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.sigma = 0.1;
opts.theta_s = linspace(0.1, pi/4, 100);
for i = 1:5
    hold on
    opts.mu = 0.25*i;
    [I_mie, D, N] = totalintensity_fun(opts);
    plot(opts.theta_s, I_mie); title('Intensity')
end
legend('1','2', '3','4','5')
%%
clc
opts.lambda = 1.15; %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.mu = 0.8;
opts.theta_s = linspace(0.1, pi/4, 100);
tic 
for i = 1:5
    hold on
    opts.sigma = 0.1*i;
    [I_mie, D, N] = totalintensity_fun(opts);
    plot(opts.theta_s, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc
%%
clc
opts.lambda = 1:0.005:1.5; %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.sigma = 0.1;
opts.theta_s = pi/6;
tic 
for i = 1:5
    hold on
    opts.mu = 0.25*i;
    [I_mie, D, N] = totalintensity_fun(opts);
    plot(opts.lambda, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc

%%
clc
opts.lambda = 1:0.01:1.5; %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.mu = 0.8;
opts.theta_s = pi/8;
tic 
for i = 1:5
    hold on
    opts.sigma = 0.1*i;
    [I_mie, D, N] = totalintensity_fun(opts);
    plot(opts.lambda, I_mie); title('itot')
end
legend('1','2', '3','4','5')
toc
%%
clc
opts.lambda = linspace(0.955, 1.7,300); %mikrometri
opts.Dmin = 0.01;
opts.Dresolution = 1; %mikrometri
opts.Dmax = 15;
opts.mu = 0.8;
opts.sigma = 0.2;
opts.theta_s = linspace(0.05, pi/2,300);
tic
[I_mie, D, N] = totalintensity_fun(opts);
toc
%%
mesh(opts.theta_s, opts.lambda, log(I_mie))
%%
clc
close all
Y = load("DATA\Ydata.mat");
Y = Y.Y;
t = linspace(0.01,pi,size(Y,2))';
% DATA
data.ydata = Y;
data.xdata = t;
%%
clc
close all
opts.lambda =linspace(0.9, 1.7, 20); %mikrometri
opts.Dresolution = 0.2; %mikrometri
opts.Dmax = 9;
opts.Dmin = 0.2;
opts.mu = 1.3;
opts.sigma = 0.5;
opts.theta_s = pi/180 * 10;
opts.m_yeast = 1.40;
opts.m_water = 1.33;

for i = 1:1:1
    tic
    [I_mie, D, N] = totalintensity_fun(opts);
    toc
    plot(opts.lambda, I_mie); title('Intensity'); hold on
    %plot(N); hold on
    pause(0.5)
end
legend('1', '2', '3')

%%

normalize(kilju)