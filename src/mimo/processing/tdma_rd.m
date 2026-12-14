function rd = tdma_rd(adc, meta, cfg)

%% Validate TDMA input

assert(strcmp(meta.mode,'tdma') && cfg.Ntx == 2);

assert(isequal(size(adc), ...
    [cfg.Ns cfg.Nrx cfg.Nchirp]));

plan = tx_plan(cfg,'tdma');

assert(isequal(meta.tx_weight,plan.weight));

assert(all(abs(meta.chirp_time_s - ...
    plan.chirp_time_s) < 1e-12));

assert(all(meta.start_freq_hz == cfg.fc));

assert(meta.fs_hz == cfg.fs);
assert(meta.slope_hz_per_s == cfg.S);


%% Range FFT

[X,rd.range_m] = range_fft_process(adc,cfg);

nr = numel(rd.range_m);

X = X(1:nr,:,:);


%% TDMA TX separation
% Channel order:
% TX1-RX1 ... TX1-RX4
% TX2-RX1 ... TX2-RX4

X = reshape(X, ...
    nr,cfg.Nvirtual,cfg.chirps_per_tx);


%% Doppler FFT configuration

dop = cfg;

dop.Nchirp = cfg.chirps_per_tx;

dop.Tchirp = cfg.tx_interval_s;


%% Doppler FFT

[rd.cube,rd.power,rd.velocity_mps] = ...
    doppler_fft_process(X,dop,false);


%% Virtual array metadata

rd.array = virtual_array( ...
    meta.tx_xyz_m,meta.rx_xyz_m);


%% TX timing offset

t = meta.chirp_time_s;

rd.delay_s = t(rd.array.tx_idx) - t(1);

end