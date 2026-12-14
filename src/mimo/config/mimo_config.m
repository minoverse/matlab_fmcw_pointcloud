function cfg = mimo_config(profile)

%% Default configuration

if nargin == 0
    profile = 'comparison';
end

cfg.profile = profile;


%% Physical constant

cfg.c = 3e8;


%% FMCW parameters

cfg.fc = 77e9;
cfg.B = 1e9;
cfg.Tchirp = 50e-6;
cfg.idle_time_s = 0;
cfg.PRI = cfg.Tchirp + cfg.idle_time_s;
cfg.Nchirp = 64;


%% Simulation profile

switch profile

    case 'v0a'

        cfg.fs = 20e6;
        cfg.Ntx = 1;
        cfg.signal_model = "legacy";
        cfg.cfar_policy = "legacy_nominal";

    case 'v0b'

        cfg.fs = 20e6;
        cfg.Ntx = 1;
        cfg.signal_model = "physical";
        cfg.cfar_policy = "legacy_nominal";

    case 'comparison'

        cfg.fs = 40e6;
        cfg.Ntx = 2;
        cfg.signal_model = "physical";
        cfg.cfar_policy = "requires_noise_calibration";

        cfg.eval_max_speed_mps = 5;
        cfg.eval_max_range_m = 50;

    otherwise

        error("Unknown simulation profile.");

end


%% Derived FMCW parameters

cfg.S = cfg.B / cfg.Tchirp;

cfg.Ns = round(cfg.fs * cfg.Tchirp);

cfg.lambda = cfg.c / cfg.fc;

cfg.range_resolution = cfg.c / (2 * cfg.B);

cfg.frame_time_s = cfg.Nchirp * cfg.PRI;


%% Single TX and TDMA parameters

cfg.chirps_per_tx = cfg.Nchirp / cfg.Ntx;

cfg.tx_interval_s = cfg.Ntx * cfg.PRI;

cfg.vmax_mps = cfg.lambda / (4 * cfg.tx_interval_s);

cfg.velocity_bin_mps = cfg.lambda / ...
    (2 * cfg.frame_time_s);


%% RX array

cfg.Nrx_az = 2;
cfg.Nrx_el = 2;

cfg.Nrx = cfg.Nrx_az * cfg.Nrx_el;

cfg.Nvirtual = cfg.Ntx * cfg.Nrx;


%% Antenna spacing

cfg.d_az = cfg.lambda / 2;
cfg.d_el = cfg.lambda / 2;


%% RX coordinates [x, y, z]

cfg.rx_xyz_m = [
    0, 0,        0;
    0, cfg.d_az, 0;
    0, 0,        cfg.d_el;
    0, cfg.d_az, cfg.d_el
];


%% TX coordinates [x, y, z]

cfg.tx_xyz_m = zeros(cfg.Ntx, 3);

for tx = 1:cfg.Ntx

    cfg.tx_xyz_m(tx, 2) = ...
        (tx - 1) * 2 * cfg.d_az;

end


%% Angle FFT

cfg.NangleFFT_az = 128;
cfg.NangleFFT_el = 128;


%% CFAR parameters

cfg.cfar.Tr = 8;
cfg.cfar.Td = 4;
cfg.cfar.Gr = 2;
cfg.cfar.Gd = 1;

cfg.cfar.Pfa = 1e-5;

end