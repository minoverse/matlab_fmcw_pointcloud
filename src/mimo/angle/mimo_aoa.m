function [az,el] = mimo_aoa(snapshot,array,cfg)

%% Virtual antenna coordinates

y = array.virtual_xyz_m(:,2);
z = array.virtual_xyz_m(:,3);


%% Spatial grid mapping

col = round((y-min(y))/cfg.d_az) + 1;
row = round((z-min(z))/cfg.d_el) + 1;

grid = zeros(max(row),max(col));

idx = sub2ind(size(grid),row,col);

assert(numel(unique(idx)) == numel(snapshot));
assert(numel(grid) == numel(snapshot));

grid(idx) = snapshot;


%% Angle FFT configuration

na = cfg.NangleFFT_az;
ne = cfg.NangleFFT_el;


%% Direction cosine axes

uy = (-na/2:na/2-1) * ...
    cfg.lambda/(na*cfg.d_az);

uz = (-ne/2:ne/2-1).' * ...
    cfg.lambda/(ne*cfg.d_el);


%% 2D Angle FFT

spectrum = abs(fftshift(fft2(grid,ne,na)));


%% Remove physically invalid directions

spectrum(uy.^2 + uz.^2 > 1) = -Inf;


%% Peak search

[~,peak] = max(spectrum(:));

[iz,iy] = ind2sub(size(spectrum),peak);


%% Angle estimation

el = asind(uz(iz));

ux = sqrt(max(0, ...
    1-uy(iy)^2-uz(iz)^2));

az = atan2d(uy(iy),ux);

end