function out = run_mimo_pipeline(adc,meta,cfg,alpha)

%% Validate CFAR threshold

validateattributes(alpha,{'double'}, ...
    {'scalar','finite','positive'});


%% Mode-specific Range-Doppler processing

rd = mimo_rd(adc,meta,cfg);

%% CFAR detection

[ratio,noise,valid] = ...
    mimo_cfar_ratio(rd.power,cfg.cfar);

detected = valid & ratio > alpha;

[r,d] = find(detected);


%% Peak grouping

[r,d] = peak_grouping_process( ...
    rd.power,r,d);


%% Allocate output

n = numel(r);

az = zeros(n,1);
el = zeros(n,1);

rawAz = zeros(n,1);

snr = zeros(n,1);


%% Snapshot processing

for i = 1:n

    snapshot = reshape( ...
        rd.cube(r(i),:,d(i)),[],1);


    %% AoA before compensation

    rawAz(i) = mimo_aoa( ...
        snapshot,rd.array,cfg);


    %% Doppler frequency estimation

    fd = 2 * rd.velocity_mps(d(i)) ...
        / cfg.lambda;


    %% TDMA Doppler phase compensation

    corrected = snapshot .* ...
        exp(-1j*2*pi*fd*rd.delay_s);


    %% AoA after compensation

    [az(i),el(i)] = mimo_aoa( ...
        corrected,rd.array,cfg);


    %% CUT to noise ratio in dB

    snr(i) = 10*log10(ratio(r(i),d(i)));

end


%% Point cloud generation

out.cloud = build_pointcloud_process( ...
    r,d,rd.range_m,rd.velocity_mps, ...
    az,el,snr);


%% Diagnostic outputs

out.raw_az = rawAz;

out.peaks = [r(:) d(:)];

out.rd = rd;

out.noise = noise;

out.detected = detected;

out.alpha = alpha;

end