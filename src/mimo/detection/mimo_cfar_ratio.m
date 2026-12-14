function [ratio,noise,valid] = ...
    mimo_cfar_ratio(power,c)

%% CFAR window size

hr = c.Tr + c.Gr;
hd = c.Td + c.Gd;


%% Training cell mask

mask = ones(2*hr+1,2*hd+1);

mask(hr+1+(-c.Gr:c.Gr), ...
    hd+1+(-c.Gd:c.Gd)) = 0;


%% Valid CUT region

rows = 1+hr:size(power,1)-hr;
cols = 1+hd:size(power,2)-hd;

assert(~isempty(rows));
assert(~isempty(cols));
assert(nnz(mask) > 0);

valid = false(size(power));

valid(rows,cols) = true;


%% Training cell noise estimation

noise = zeros(size(power));

noise(rows,cols) = conv2( ...
    power,mask/nnz(mask),'valid');


%% CUT to noise ratio

ratio = zeros(size(power));

ratio(valid) = power(valid) ./ ...
    max(noise(valid),realmin);

end