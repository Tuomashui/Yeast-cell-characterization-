function [mie_tot, D, N] = totalintensity_fun(options)
D = options.D;
r = D./2;
N = lognpdf(D, options.Dmu, options.Dsigma);
theta = options.theta_s;
lambda = options.lambda;
T = size(N,1);
wvl = length(lambda);
mie_tot = zeros(T, wvl);

for i = 1:wvl
    I_mie_r = zeros(T, length(r));
    for k = 1:length(r)
        I_mie = mie_fun(theta, lambda(i), r(k), options.m_yeast, options.m_water);
        I_mie_r(:,k) = I_mie;
    end

    for t = 1:T
        Nnorm = N(t,:) ./ sum(N(t,:));
        mie_tot(t,i) = sum(I_mie_r(t,:) .* Nnorm);
    end
end

end