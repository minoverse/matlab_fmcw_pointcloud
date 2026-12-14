function plan = ddma_plan(cfg)

%% Configuration

N = cfg.Nchirp;

assert(cfg.Ntx == 2);
assert(mod(N,4) == 0);

k = (0:N-1).';


%% Transmission mode

plan.mode = 'ddma';


%% Chirp timing

plan.chirp_time_s = k * cfg.PRI;


%% Carrier frequency

plan.start_freq_hz = repmat(cfg.fc,N,1);


%% Doppler frequency offsets

plan.shift_bins = [0 N/2];


%% TX phase coding
% TX1: 0 degree
% TX2: alternating 0 and 180 degrees
% Equal total transmitted energy

plan.weight = [ones(N,1) (-1).^k] / sqrt(2);

end