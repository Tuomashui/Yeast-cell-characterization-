function [mie_tot, numerical_error, mie_angle, D, N_dist] = totalintensity_fun(options)
D = options.D;
r = options.D./2;

w = options.NW;
N1 = w * lognpdf(options.D, options.Dmu, options.Dsigma);
N2 = (1-w) * lognpdf(options.D, options.Dmu * options.muW, options.Dsigma * options.sigmaW);
N_dist = N1 + N2;
size(N_dist);
if size(N_dist,2) < 150
    disp('Check D datapoint amount!')
end
numerical_error = trapz(D,N_dist,2);
theta = options.theta_s;
lambda = options.lambda;
T = size(N_dist,1);
wvl = length(lambda);
angle = length(theta);
mie_tot = zeros(T,wvl,angle);
mie_angle = zeros(T,wvl);
for s = 1:angle
    for i = 1:wvl
        for t = 1:T
            I_mie = mie_fun(theta(s), lambda(i), r, options.m_yeast(t), options.m_water);
            I = I_mie';
            N = N_dist(t,:);
            size(I);
            size(N);
            size(D);
            mie_tot(t,i,s) = trapz(D, I .* N); % intensiteetti integraali 
        end
    end
    %progress = floor((s / angle) * 100);
    %disp(['Progress: ' num2str(progress) '%']);
end
if angle > 2
    for t = 1:T
        for i = 1:wvl
            mie_angle(t,i) = trapz(theta,...
                squeeze(mie_tot(t,i,:)).*sin(theta));
        end
    end
    mie_angle = mie_angle ./ max(mie_angle);
else
    mie_tot = squeeze(mie_tot);
end