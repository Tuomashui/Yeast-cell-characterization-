function ss = ssfun_matern(theta, data)
Y = data.ydata(:,2:end);
lambda_vec = linspace(0.956, 1.702, 128)'; %mikrometri
lambda = lambda_vec(1:data.lambdastep:end,:); %mikrometri
opts.t = data.xdata;
opts.D = linspace(0.0001, 50, 300);
opts.Dmu = theta(1); %theta(2) ./ (1 + ((theta(2)-theta(1))/theta(1)).*exp(-theta(3).*opts.t));
opts.Dsigma  = theta(2);
opts.k  = theta(3);
I = integral_fun(data, opts);
ss = 0;
%%%%%%%%%%%%%%
GP_OPTION = 0;
%%%%%%%%%%%%%%
if GP_OPTION == 1
    for t = 1:length(opts.t)
        y = Y(:,t);
        model_t = I(:,t);
        residual = y - model_t;
        % GP covariance
        [~,~,C] = GP_fun_ss(residual,lambda);
        L = chol(C,'lower');
        alpha = L'\(L\residual);
        ss = ss + 0.5*residual'*alpha + sum(log(diag(L))) + 0.5*length(y)*log(2*pi);
    end
else
    ss = sum((Y - I).^2);
end

end