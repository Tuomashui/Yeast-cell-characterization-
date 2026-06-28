function [mie_tot, D, N] = totalintensity_fun(options)
D = options.D;
r = D./2;
N = lognpdf(D, options.Dmu, options.Dsigma);
%trapz(D,N,2)
theta = options.theta_s;
lambda = options.lambda;
T = size(N,1);
wvl = length(lambda);
mie_tot = zeros(T, wvl);

for i = 1:wvl
    I = zeros(T, length(r));
    for k = 1:length(r)
        I_mie = mie_fun(theta, lambda(i), r(k), options.m_yeast, options.m_water);
        I(:,k) = I_mie;
    end
    for t = 1:T
        mie_tot(t,i) = trapz(D, I .* N);
    end
end

end