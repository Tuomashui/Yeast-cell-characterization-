clc;
clearvars; close all;
data = load("turbo_kilju_täysi.mat");
data = data.data;
data = data(2:1000:end,2:end);

A = table2array(data);

% Aallonpituudet
lambda = A(1,2:end);

% Aika
time = A(2:end,1);

% Mittausdata
Z = A(2:end,2:end);

% 2D-hila
[X,Y] = meshgrid(time,lambda);

% Data aallonpituus x aika
Z = Z';

% 3D-kuutio
cube = zeros(length(lambda),length(time),length(time));

for i = 1:length(time)
    cube(:,:,i) = Z;
end

% Koordinaatit
Xcube = repmat(X,1,1,length(time));
Ycube = repmat(Y,1,1,length(time));

% Tallenna
save('data_cube.mat','cube','Xcube','Ycube','lambda','time');

% 3D-kuutio
cube = zeros(length(lambda),length(time),length(time));

for i = 1:length(time)
    cube(:,:,i) = Z;
end

% Tallenna 3D-kuutio monisivuisena TIFF-tiedostona
filename = 'data_cube.tif';

t = Tiff(filename,'w');

for k = 1:size(cube,3)

    setTag(t,'ImageLength',size(cube,1));
    setTag(t,'ImageWidth',size(cube,2));
    setTag(t,'Photometric',Tiff.Photometric.MinIsBlack);
    setTag(t,'BitsPerSample',64);
    setTag(t,'SamplesPerPixel',1);
    setTag(t,'SampleFormat',Tiff.SampleFormat.IEEEFP);
    setTag(t,'PlanarConfiguration',Tiff.PlanarConfiguration.Chunky);

    write(t,cube(:,:,k));

    if k < size(cube,3)
        writeDirectory(t);
    end
end

close(t);