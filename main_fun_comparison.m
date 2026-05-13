clc
close all
clearvars
load('DATA\etanolref_absorb.mat')
load('DATA\etanolref_intens.mat')
load('DATA\turbo_kilju_täysi.mat')
load('DATA\sorted_etanol.mat')
dataraw = data{2:100:end-70000,2:128}; % idx 1 on datetime
data = dataraw';
data0 = data + abs(min(data));
%data0 = normalize(data,2);
%data0 = etanol_normed;
x_wvl = linspace(1, 1, 1);
wvl_idx = 10;
%data0 = normalize(data0,2);

LOOP = size(data0,2);
while LOOP <= size(data0,2)
    data = data0(:,1:LOOP);
    LOOP = LOOP + 1; % add 10 timesteps at one loop
    %%%%%%%%%%%%%%%%%%%%%%%%%
    gpdata = GP_fun(data);
    KF_data = KF_fun(data);
    msc = msc_fun(data);
    emsc = emsc_fun(gpdata);
    sgaidx = sga_fun(data, wvl_idx);
    sgadata = data(sgaidx, :);
end
    mean_data   = mean(data, 2);
    mean_gp     = mean(gpdata, 2);
    mean_kf     = mean(KF_data, 2);
    mean_msc    = mean(msc, 2);
    mean_emsc   = mean(emsc, 2);
    mean_sga    = mean(sgadata, 2);
    d_data   = gradient(mean_data);
    d_gp     = gradient(mean_gp);
    d_kf     = gradient(mean_kf);
    d_msc    = gradient(mean_msc);
    d_emsc   = gradient(mean_emsc);
    d_sga    = gradient(mean_sga);
    %data = data - normalize(msc);
    %data0 = (data0 - mean(emsc));
    %data0 = data0 + abs(min(min(data0)));
    
    % PCA NNMF
    [coeff, score, explained] = pca(data);
    pcomp1 = coeff(:,1) * score(:,1)';
    pcomp2 = coeff(:,2) * score(:,2)';
    pcomp3 = coeff(:,3) * score(:,3)';
    DATAHANDLE = pcomp2' + abs(min(min(pcomp2))); % USE THIS EVERYWHERE
    %DATAHANDLE = normalize(DATAHANDLE,2);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % NNMF
    opts = statset('MaxIter', 2000);
    [W, H] = nnmf(data, 4,'algorithm', 'als','replicates', 30,'options', opts);
    H = H';
    [gp_W, gp_H] = nnmf(gpdata, 4,'algorithm', 'als','replicates', 30,'options', opts);
    gp_H = gp_H';
    alcohol_prcnt = H(end,1) * 100;
    sugar_prcnt = H(end,2) * 100;
    %disp(['Sugar: ', num2str(sugar_prcnt), ' alcohol: ', num2str(alcohol_prcnt)])
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % DERIVATIVES
        % 1. 2.
    diff1_data = zeros(size(data));
    diff2_data = zeros(size(data));
    
    for i = 1:size(data, 2)
        diff1_data(:,i) = gradient(data(:,i));
        diff2_data(:,i) = gradient(diff1_data(:,i));
    end
    %%%%%%%%%%%%%%%%%%%%%%
    % FIGURE SETUP
    FIGROW = 5;
    FIGCOL = 3;
    %
    %%%%%%%%%%%%%%%%%%%%%%
%%
subplot(FIGROW,FIGCOL,1); plot(pcomp1');         title('PCA1'); 
subplot(FIGROW,FIGCOL,2); plot(pcomp2');         title('PCA2'); 
subplot(FIGROW,FIGCOL,3); plot(pcomp3');         title('PCA3');
subplot(FIGROW,FIGCOL,4); plot(W);               title('NNMF'); 
subplot(FIGROW,FIGCOL,5); plot(H);               title('NNMF'); 
subplot(FIGROW,FIGCOL,6); plot(gp_W);            title('Gaussian Process NNMF'); 
subplot(FIGROW,FIGCOL,7); plot(gp_H);            title('Gaussian Process NNMF');
subplot(FIGROW,FIGCOL,8); plot(gpdata(25,:));   title('GP data index: 50')
subplot(FIGROW,FIGCOL,9); mesh(DATAHANDLE);     title('Datahandle Mesh')
subplot(FIGROW,FIGCOL,10); mesh(data0);           title('data0 Mesh - baseline')
subplot(FIGROW,FIGCOL,11); plot(coeff(:,1), coeff(:,2), 'mo'); xlabel('PC1'); ylabel('PC2')

subplot(FIGROW,FIGCOL,12); hold on; 
colors = parula(size(gpdata,2)); % tai parula, hsv, turbo
for i = 1:(size(gpdata,2))
    plot(gpdata(:, i), Color=colors(i,:));
end
xlabel('Aika'); ylabel('Absorptio');            title('GP realisation');    % GAUSSIAN PROCESS
subplot(FIGROW,FIGCOL,13); hold on;             title('1. derivative')      % DERIVATIVE
colors = parula(size(diff1_data, 2));
plot_len = size(diff1_data, 2);
for i = 1:plot_len
    plot(diff1_data(:,i)', 'Color', colors(i,:))
end

subplot(FIGROW,FIGCOL,14); hold on; title('2. derivative') % 2. DERIVATIVE
for i = 1:plot_len
    plot(diff2_data(:,i)', 'Color', colors(i,:))
end
subplot(FIGROW,FIGCOL,15); hold on; plot(mean(msc,2),'m--'); plot((mean(gpdata,2)), 'r-'); plot((mean(emsc,2)), 'g--'); legend('MSC', 'DATA', 'EMSC')

pause(0.5)
hold off



figure;
subplot(2,2,1);
plot(mean_data - mean_gp);
title('Poistettu baseline (GP)');
xlabel('Aallonpituusindeksi'); ylabel('Absorbanssi');

subplot(2,2,2);
plot(mean_data - mean_kf);
title('Poistettu baseline (KF)');
xlabel('Aallonpituusindeksi');

subplot(2,2,3);
plot(mean_data - mean_msc);
title('Poistettu baseline (MSC)');
xlabel('Aallonpituusindeksi');

subplot(2,2,4);
plot(mean_data - mean_emsc);
title('Poistettu baseline (EMSC)');
xlabel('Aallonpituusindeksi');

sgtitle('Keskiarvoistettu pohjaviiva');

figure;
idx = 30;
% 1.
subplot(3,2,1);
plot(data(:,idx));
title('Alkuperäinen data');
xlabel('Aallonpituusindeksi');
ylabel('Absorbanssi');

% 2. GP
subplot(3,2,2);
plot(data(:,idx), 'm--'); hold on;
plot(gpdata(:,idx), 'b');
title('GP baseline removal');
legend('Original');

% 3. Kalman filter
subplot(3,2,3);
plot(data(:,idx), 'm--'); hold on;
plot(KF_data(:,idx), 'b');
title('Kalman filter');
legend('Original');

% 4. MSC
subplot(3,2,4);
plot(data(:,idx), 'm--'); hold on;
plot(msc(:,idx), 'b');
title('MSC');
legend('Original');

% 5. EMSC
subplot(3,2,5);
plot(data(:,idx), 'm--'); hold on;
plot(emsc(:,idx), 'b');
title('EMSC');
legend('Original');

% 6. SGA (valitut pisteet)
subplot(3,2,6);
plot(data(:,idx), 'm--'); hold on;
plot(sgadata(:,idx), 'b'); % oletetaan ensimmäinen valittu
title('SGA');
legend('Original');
sgtitle('Pohjaviivan poistomenetelmien vertailu');