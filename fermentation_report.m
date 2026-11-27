function fermentation_report(rows,out)
% FERMENTATION_REPORT  Profile and fit the selected measured spectra.
% Example: fermentation_report([1001 5001 9001],fullfile(pwd,'results_figures'))
repo=fileparts(mfilename('fullpath'));
addpath(fullfile(repo,'functions'),genpath(fullfile(repo,'mcmcstat-master')));
raw=load(fullfile(repo,'DATA','heinakuu25Turbot.mat'),'heinaturboABS');
g=load(fullfile(repo,'DATA','2026','mie_grid800.mat'),'mie');
data=g.mie;
if nargin<1 || isempty(rows), rows=[1001 5001 9001]; end
if nargin<2, out=fullfile(repo,'results_figures','fermentation'); end
validateattributes(rows,{'numeric'},{'vector','integer','positive','increasing','<=',size(raw.heinaturboABS,1)});
if ~isfolder(out), mkdir(out); end
lambda=data.lambda(:);
observed=double(raw.heinaturboABS(rows,:)).';
assert(size(observed,1)==numel(lambda) && all(isfinite(observed),'all'),'Invalid measured spectra.');
hours=(rows(:)-1)*3/3600; % Reported three-second acquisition interval
radii=unique([0.5:0.025:8,8.1:0.1:25]);
widths=unique([logspace(-3,0,41),0.15]);
r=data.radius(:);
dr=diff(r);
weights=[dr(1);dr(1:end-1)+dr(2:end);dr(end)]/2;
if ~isfield(data,'Q_FS'), data.Q_FS=data.Q_scaF; end
kernel=(data.Q_ext-data.Q_FS).*(pi*r.'.^2);
n=numel(rows);
fit=zeros(size(observed));
summary=zeros(n,9);
ranges=zeros(0,4);
chains=zeros(0,8);
deviance=zeros(numel(radii),n);
model.ssfun=@mie_ssfun;
model.sigma2=1;
options=struct('nsimu',15000,'burnintime',3500,'method','dram','updatesigma',0, ...
    'verbosity',0,'waitbar',0,'qcov',repmat(0.005^2,1,5));
colors=flipud(parula(n));
for j=1:n
    y=observed(:,j);
    rss0=sum((y-mean(y)).^2);
    assert(rss0>0,'Constant spectrum at row %d: RSS reduction is undefined.',rows(j));
    cost=inf(size(radii));
    nuisance=nan(numel(radii),4);
    for i=1:numel(radii)
        objective=@(s) profileWidth(s,radii(i),y,r,weights,kernel);
        vals=arrayfun(objective,widths);
        [best,kbest]=min(vals);
        if ~isfinite(best), continue; end
        width=widths(kbest);
        left=[Inf vals(1:end-1)]; right=[vals(2:end) Inf];
        for k=find(isfinite(vals) & vals<=left & vals<=right & (vals<left | vals<right))
            [w,v]=fminbnd(objective,widths(max(1,k-1)),widths(min(end,k+1)), ...
                optimset('Display','off','TolX',1e-6));
            if v<best, best=v; width=w; end
        end
        [cost(i),nuisance(i,:)]=objective(width);
    end
    [best,iBest]=min(cost);
    assert(isfinite(best),'No feasible radius for row %d.',rows(j));
    theta=[log(radii(iBest)),nuisance(iBest,:)];
    fit(:,j)=integral_fun(data,theta);
    rss=sum((y-fit(:,j)).^2);
    summary(j,:)=[rows(j),hours(j),radii(iBest),theta(2:4),sqrt(rss0/numel(y)),sqrt(rss/numel(y)),1-rss/rss0];
    d=2*(cost-best);
    deviance(:,j)=d(:);
    inside=d<=3.84146;
    first=find(diff([false inside])==1); last=find(diff([inside false])==-1);
    for k=1:numel(first)
        ranges(end+1,:)=[rows(j),hours(j),radii(first(k)),radii(last(k))]; %#ok<AGROW>
    end
    starts=find(inside & cost<=[Inf cost(1:end-1)] & cost<[cost(2:end) Inf]);
    starts=unique([starts iBest]);
    if numel(starts)==1
        % Add a separated feasible start even for a single supported minimum.
        alt=cost; alt(abs(log(radii/radii(iBest)))<log(1.5))=Inf;
        [value,k]=min(alt);
        if isfinite(value), starts=unique([starts k]); end
    end
    data.xdata=1; data.ydata=[lambda y];
    for k=starts
        p=nuisance(k,:);
        params={{'mu',log(radii(k)),log(0.5),log(25)};{'sigma',p(1),0.001,1}; ...
            {'I0',p(2),0,1};{'Baseline',p(3),-Inf,Inf};{'logNoise',p(4),log(1e-6),0}};
        rng(1701+k,'twister');
        [result,chain]=mcmcrun(model,data,params,options);
        retained=chain(3501:5:end,:);
        q=prctile(exp(retained(:,1)),[2.5 50 97.5]);
        pred=integral_fun(data,median(retained,1));
        chains(end+1,:)=[rows(j),hours(j),radii(k),q,sqrt(mean((pred-y).^2)),1-result.rejected]; %#ok<AGROW>
    end
    fprintf('Row %d: radius %.3f, RSS reduction %.3f, %d chains\n',rows(j),radii(iBest),summary(j,end),numel(starts));
end
writeTable(summary,{'row','hours','radius_um','log_width','relative_scale','offset','baseline_RMSE','mie_RMSE','RSS_reduction'},out,'fit_summary');
writeTable(ranges,{'row','hours','lower_um','upper_um'},out,'radius_ranges');
writeTable(chains,{'row','hours','start_um','q025_um','median_um','q975_um','RMSE','acceptance'},out,'chain_summary');
writeTable([radii(:) deviance],['radius_um',cellstr(compose('row_%d',rows(:))).'],out,'profile_deviance');
f=figure('Color','w');
selected=unique(round(linspace(1,n,min(3,n))));
for k=1:numel(selected)
    j=selected(k);
    subplot(numel(selected),2,2*k-1);
    plot(lambda,observed(:,j),'k.'); hold on; plot(lambda,fit(:,j),'Color',colors(j,:));
    title(sprintf('%.2f h',hours(j))); ylabel('Absorbance'); xlabel('Wavelength (\mum)');
    if k==1, legend('Measured','Mie fit','Location','best'); end
    subplot(numel(selected),2,2*k);
    plot(lambda,observed(:,j)-fit(:,j),'Color',colors(j,:)); yline(0,'k:');
    ylabel('Residual absorbance'); xlabel('Wavelength (\mum)');
end
saveFigure(f,out,'measured_spectra',16,5*numel(selected));
f=figure('Color','w'); hold on
for k=1:size(ranges,1)
    j=find(rows==ranges(k,1),1);
    plot(repmat(hours(j),1,2),ranges(k,3:4),'.-','Color',colors(j,:),'LineWidth',2);
end
plot(hours,summary(:,3),'kd','MarkerFaceColor','k','DisplayName','Best fit');
xlabel('Elapsed time (h)'); ylabel('Model-estimated median radius (\mum)'); grid on
saveFigure(f,out,'supported_radii',14,9);
write_fermentation_tex(out);
end

function [nll,p]=profileWidth(s,radius,y,r,weights,kernel)
w=lognpdf(r,log(radius),s).*weights;
mass=sum(w); p=nan(1,4);
if ~isfinite(mass) || abs(1-mass)>0.05, nll=Inf; return; end
x=kernel*(w/mass);
xc=x-mean(x);
scale=max(0,min(1,(xc.'*(y-mean(y)))/max(realmin,xc.'*xc)));
offset=mean(y)-scale*mean(x); % Signed absorbance relative to the reference
rss=sum((y-scale*x-offset).^2);
noise=max(1e-6,min(1,sqrt(rss/numel(y))));
nll=numel(y)*log(noise)+rss/(2*noise^2);
p=[s scale offset log(noise)];
end

function writeTable(values,names,out,name)
writetable(array2table(values,'VariableNames',names),fullfile(out,[name '.csv']));
end

function saveFigure(f,out,name,w,h)
set(findall(f,'Type','axes'),'FontSize',9);
set(f,'PaperUnits','centimeters','PaperSize',[w h], ...
    'PaperPositionMode','manual','PaperPosition',[0 0 w h]);
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters');
end