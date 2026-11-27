% Compare three radius initializations on one reproducible synthetic spectrum.
repo = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(repo,'mcmcstat-master')), fullfile(repo,'functions'));
gridFile = load(fullfile(repo,'DATA','2026','mie_grid800.mat'),'mie');
data = gridFile.mie;
data.xdata = 1;
truth = [log(7), 0.15, 0.2, 0.15, log(0.15)];
clean = integral_fun(data,truth);
rng(42,'twister');
y = clean(:) + 0.15*randn(numel(clean),1);
lambda = linspace(0.956,1.702,numel(y)).';
data.ydata = [lambda,y];
model.ssfun = @mie_ssfun;
options = struct('nsimu',15000,'burnintime',3500,'method','dram', ...
    'updatesigma',0,'verbosity',0,'waitbar',0,'qcov',repmat(0.005^2,1,5));
starts = [1 4 7];
colors = flipud(parula(3));
f = figure('Color','w');
subplot(2,1,1); hold on
ylabel('Median radius (\mum)'); xlabel('MCMC iteration');
yline(7,'k:','True radius','HandleVisibility','off');
xline(3500,'k:','Burn-in','HandleVisibility','off');
subplot(2,1,2); hold on
plot(lambda,y,'k.','DisplayName','Observations');
xlabel('Wavelength (\mum)'); ylabel('Absorbance');
summary = zeros(numel(starts),5);
for k = 1:numel(starts)
    rng(1701,'twister'); % Common random seed isolates initialization.
    params = {{'mu',log(starts(k)),log(0.5),log(25)}; ...
        {'sigma',0.15,0.001,1}; {'I0',0.2,0,1}; {'Baseline',0.15,0,5}; ...
        {'covNoise',log(0.15),log(1e-6),log(1)}};
    [~,chain] = mcmcrun(model,data,params,options);
    keep = chain(3501:5:end,:);
    radius = exp(keep(:,1));
    fit = integral_fun(data,mean(keep,1));
    q = prctile(radius,[2.5 50 97.5]);
    fprintf('START %g  radius quantiles %.5f %.5f %.5f  RMSE %.5f\n', ...
        starts(k),q(1),q(2),q(3),sqrt(mean((fit(:)-y).^2)));
    summary(k,:) = [starts(k),q,sqrt(mean((fit(:)-y).^2))];
    name = sprintf('Start %g \\mum',starts(k));
    subplot(2,1,1); plot(exp(chain(:,1)),'Color',colors(k,:),'DisplayName',name);
    subplot(2,1,2); plot(lambda,fit,'Color',colors(k,:),'DisplayName',name);
end
subplot(2,1,1); legend('Location','best');
subplot(2,1,2); legend('Location','best');
out = fullfile(repo,'results_figures');
if ~isfolder(out), mkdir(out); end
exportgraphics(f,fullfile(out,'radius_start_comparison.pdf'),'ContentType','vector');
writetable(array2table(summary,'VariableNames',{'start_um','q025_um','median_um','q975_um','RMSE'}),fullfile(out,'radius_start_comparison.csv'));
