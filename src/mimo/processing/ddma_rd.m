function rd = ddma_rd(adc,meta,cfg)

%% DDMA configuration

plan = ddma_plan(cfg);

N = cfg.Nchirp;


%% Validate ADC metadata

assert(strcmp(meta.mode,'ddma'));

assert(isequal(size(adc), ...
    [cfg.Ns cfg.Nrx N]));

assert(isequal(meta.tx_weight, ...
    plan.weight));

assert(isequal(meta.chirp_time_s, ...
    plan.chirp_time_s));

assert(isequal(meta.start_freq_hz, ...
    plan.start_freq_hz));

assert(meta.fs_hz == cfg.fs);

assert(meta.slope_hz_per_s == cfg.S);


%% Range FFT

[X,rd.range_m] = range_fft_process(adc,cfg);

nr = numel(rd.range_m);


%% Full Doppler FFT

dop = cfg;

dop.Tchirp = cfg.PRI;

[Y,~,v] = doppler_fft_process( ...
    X(1:nr,:,:),dop,false);


%% Common Doppler bins

b = -N/4:N/4-1;


%% TX Doppler band mapping
% Circular indexing handles FFT wrapping.

ix = 1 + mod( ...
    N/2 + b(:) + plan.shift_bins,N);


%% Separate TX channels

tx1 = Y(:,:,ix(:,1));

tx2 = Y(:,:,ix(:,2));


%% Construct virtual RD cube

rd.cube = cat(2,tx1,tx2);


%% Physical velocity axis

rd.velocity_mps = v(ix(:,1));


%% Noncoherent channel power summation

rd.power = squeeze( ...
    sum(abs(rd.cube).^2,2));


%% Virtual antenna geometry

rd.array = virtual_array( ...
    meta.tx_xyz_m,meta.rx_xyz_m);


%% Simultaneous TX timing

rd.delay_s = zeros(cfg.Nvirtual,1);


%% Diagnostic information

rd.bin_map = ix;

end