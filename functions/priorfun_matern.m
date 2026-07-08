function prior = priorfun_matern(data, theta)
    disp('täällä näin priorissa')
    [gp_data, K] = GP_fun(data);

    gp = gp_data(:);

    K = K + 1e-8*eye(size(K));

    L = chol(K,'lower');

    alpha = L'\(L*gp);

    prior = -0.5*gp'*alpha ...
            -sum(log(diag(L)));

    % lisäksi normaalipriori theta:lle
    prior = prior -0.5*(theta./0.05)^2;

end