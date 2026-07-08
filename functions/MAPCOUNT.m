clc

ssq = zeros(size(C,1),1);

for i = 1:size(C,1)
    % mcmcssfun(par,data,local,modelfun)
    ssq(i) = mcmcssfun(C(i,:), data, [0], @modelfun);
end

[~, idx] = min(ssq);
map = C(idx,:);


%%
opts.NW = map(1);

I = totalintensity_fun(opts);

plot(data.ydata,'b--')
hold on
plot(I, 'y.-')