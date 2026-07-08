function ss = ssfun_matern(theta, data)

    Y = data.ydata(:,2:end);

    opts.t = data.xdata;
    opts.lambda = linspace(0.956, 1.702, 128)'; %mikrometri
    opts.lambda = opts.lambda(1:10:end,:); %mikrometri
    lambda = opts.lambda;
    % * opts.tsize;
    opts.m_water = 1.331;
    opts.m_yeast = 1.4;
    angle = asin(0.22);
    opts.theta_s = angle;
    %opts.NW = theta(1);
    opts.Dmu = theta(1)+theta(2)*opts.t;
    opts.Dsigma = theta(3);
    %opts.muW = theta(3);
    opts.m_yeast = 1.4;

    opts.sigmaW = 1;
    opts.D = linspace(0.0001,35,300);
    model = totalintensity_fun(opts);

    ss = 0;
    for t = 1:length(opts.t)
        y = Y(:,t);
        model_t = model(:,t);
    
        residual = y(:) - model_t(:);
    
        % GP covariance
        [~,~,C] = GP_fun_ss(residual,lambda);
    
        L = chol(C,'lower');
    
        alpha = L'\(L\residual);
    
        ss = ss + 0.5*residual'*alpha ...
            + sum(log(diag(L))) ...
            + 0.5*length(y)*log(2*pi);
    end
end