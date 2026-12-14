function array = virtual_array(tx_xyz_m, rx_xyz_m)

%% Validate antenna coordinates

validateattributes(tx_xyz_m, {'double'}, ...
    {'nonempty','real','finite','2d','ncols',3});

validateattributes(rx_xyz_m, {'double'}, ...
    {'nonempty','real','finite','2d','ncols',3});


%% Number of antennas

Ntx = size(tx_xyz_m, 1);
Nrx = size(rx_xyz_m, 1);

Nvirtual = Ntx * Nrx;


%% Initialize virtual array

array.tx_xyz_m = tx_xyz_m;
array.rx_xyz_m = rx_xyz_m;

array.tx_idx = zeros(Nvirtual, 1);
array.rx_idx = zeros(Nvirtual, 1);

array.virtual_xyz_m = zeros(Nvirtual, 3);


%% Generate virtual antenna coordinates

channel = 1;

for tx = 1:Ntx

    for rx = 1:Nrx

        array.tx_idx(channel) = tx;
        array.rx_idx(channel) = rx;

        array.virtual_xyz_m(channel, :) = ...
            tx_xyz_m(tx, :) + rx_xyz_m(rx, :);

        channel = channel + 1;

    end

end

end