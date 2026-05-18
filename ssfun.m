function ss = ssfun(theta, data)

y = data.ydata;

model_y = theta(1) * ones(size(y));

ss = sum((y - model_y).^2);

end