% Radius profile likelihood with the nuisance-parameter bounds from main.m.
repo = fileparts(mfilename('fullpath'));
addpath(fullfile(repo,'functions'));
gridFile = load(fullfile(repo,'DATA','2026','mie_grid800.mat'),'mie');
data = gridFile.mie;
truth = [1 7];
rng(42,'twister');
noise = 0.15*randn(size(data.Q_ext,1),1);
radii = unique([0.5:0.025:8, 8.1:0.1:25, truth]);
widths = unique([logspace(-3,0,41), 0.15]);
options = optimset('Display','off','TolX',1e-6);
nll = inf(numel(radii),2);
% Precompute the trapezoidal weights used by integral_fun.
r = data.radius(:);
dr = diff(r);
weights = [dr(1); dr(1:end-1)+dr(2:end); dr(end)]/2;
if isfield(data,'Q_FS'), forward = data.Q_FS; else, forward = data.Q_scaF; end
kernel = (data.Q_ext-forward).*(pi*r.'.^2);
for j = 1:2
    clean = integral_fun(data,[log(truth(j)),0.15,0.2,0.15,log(0.15)]);
    y = clean(:)+noise;
    for i = 1:numel(radii)
        objective = @(s) profileNLL(s,radii(i),y,r,weights,kernel);
        vals = arrayfun(objective,widths);
        best = min(vals);
        for k = find(isfinite(vals) & vals <= [Inf vals(1:end-1)] & vals <= [vals(2:end) Inf])
            left = widths(max(1,k-1)); right = widths(min(end,k+1));
            [~,v] = fminbnd(objective,left,right,options);
            best = min(best,v);
        end
        nll(i,j) = best;
    end
end
delta = 2*(nll-min(nll,[],1));
f = figure('Color','w');
for j=1:2
    subplot(2,1,j);
    plot(radii,delta(:,j),'LineWidth',1.3); hold on
    xline(truth(j),'k:'); yline(3.84146,'r--');
    ylim([0 20]); xlim([0.5 25]); grid on
    xlabel('Fixed median radius (\mum)'); ylabel('2 \Delta negative log-likelihood');
    title(sprintf('True median radius %g \\mum',truth(j)));
    [~,idx]=min(nll(:,j));
    inside=delta(:,j)<=3.84146;
    first=find(diff([false;inside])==1);
    last=find(diff([inside;false])==-1);
    fprintf('Truth %g, best grid radius %.4f, below-threshold grid ranges:\n',truth(j),radii(idx));
    disp([reshape(radii(first),[],1),reshape(radii(last),[],1)]);
end
out=fullfile(repo,'results_figures');
if ~isfolder(out), mkdir(out); end
exportgraphics(f,fullfile(out,'radius_profiles.pdf'),'ContentType','vector');
writetable(table(radii(:),delta(:,1),delta(:,2),'VariableNames', ...
    {'radius_um','deviance_true_1um','deviance_true_7um'}),fullfile(out,'radius_profiles.csv'));

function value=profileNLL(width,radius,y,r,weights,kernel)
    density=lognpdf(r,log(radius),width).*weights;
    mass=sum(density);
    if ~isfinite(mass) || abs(1-mass)>0.05
        value=Inf; return
    end
    x=kernel*(density/mass);
    % Least squares over a rectangle: test its four edges and interior.
    slope=sum((x-mean(x)).*(y-mean(y)))/sum((x-mean(x)).^2);
    scales=[0;1;max(0,min(1,[x.'*y;x.'*(y-5)]/(x.'*x)))];
    offsets=[max(0,min(5,[mean(y);mean(y-x)]));0;5];
    intercept=mean(y)-slope*mean(x);
    if slope>=0 && slope<=1 && intercept>=0 && intercept<=5
        scales(end+1)=slope; offsets(end+1)=intercept;
    end
    rss=min(sum((y-x*scales.'-offsets.').^2,1));
    sd=max(1e-6,min(1,sqrt(rss/numel(y))));
    value=numel(y)*log(sd)+rss/(2*sd^2);
end