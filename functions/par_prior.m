function prior = par_prior(par,pri_mu,pri_sig)

Dmu    = par(1);
Dsigma = par(2);

prior = 0;

% Dmu Normal
prior = prior + (Dmu-pri_mu(1))^2/(2*pri_sig(1)^2);

% Dsigma Gamma
shape = 3;
scale = 0.2;

if Dsigma <= 0
    prior = Inf;
else
    prior = prior - 2*log(gampdf(Dsigma,shape,scale));
end

end