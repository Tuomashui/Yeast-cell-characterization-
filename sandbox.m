clc
close all
clearvars

includeFolders = genpath('mcmcstat-master'); % kaikki alikansiot
addpath( includeFolders );

includeFolders = genpath('functions'); % kaikki alikansiot
addpath( includeFolders );


options.lambda = linspace(0.9,1.7,50);
options.Dresolution = 0.01; % MAX 25
options.mu = 2;
options.sigma = 1;
amplitude = 0;
options.theta_s = linspace(-0.01, 2*pi+0.01, 50); % intensiteetti räjähtää suureksi kun ollaan tasan cos(pi) = 0
itot_save = [];
for i = 1:10

    options.mu = i;
tic
[itot, D, N, I_mie, K_abs, K_ext, K_sca] = totalintensity_fun(options);
toc

itot_save = cat(3,itot_save,itot);
%figure; mesh(options.lambda, options.theta_s,itot)
end
figure; 
for i = 1:10
mesh(options.lambda, options.theta_s,itot_save(:,:,i))
pause
end

figure; hold on; grid on;
subplot(3,2,1)
plot(itot); title('itot')
subplot(3,2,2)
plot(I_mie); title('I_{mie}')
subplot(3,2,3)
plot(K_abs); title('K_{abs}')
subplot(3,2,4)
plot(K_ext); title('K_{ext}')
subplot(3,2,5)
plot(K_sca); title('K_{sca}')
subplot(3,2,6)
plot(D, N, 'LineWidth', 2)
xlabel('Diameter (\mum)')
ylabel('N(D)') ; title('Cell size distribution')
%figure;
%plot(options.lambda, itot)
%mesh(options.lambda, options.theta_s, log(real(itot)));
%xlabel('Lambda')
%ylabel('angle')
%zlabel('Intensity')

% figure
% polarplot(options.theta_s,itot(1:40,:)) 


%%
% clearvars; clc; close all;
% theta = linspace(0+0.01,pi-0.01,100);
% L = 2;
% mu = cos(theta);
% P_temp = legendre(L ,mu);
% P = squeeze(P_temp(2,:));
% pi_L = P ./ sin(theta);
% 
% 
% 
% mu = cos(theta);
% 
% % P_L^1
% P_L = legendre(L, mu);
% pi_L = -squeeze(P_L(2,:)) ./ sin(theta);
% 
% % pi_(L-1)
% if L == 1
%     pi_Lm1 = zeros(size(theta));
% else
%     P_Lm1 = legendre(L-1, mu);
%     pi_Lm1 = -squeeze(P_Lm1(2,:)) ./ sin(theta);
% end
% 
% tau_L = L .* mu .* pi_L - (L + 1) .* pi_Lm1;
