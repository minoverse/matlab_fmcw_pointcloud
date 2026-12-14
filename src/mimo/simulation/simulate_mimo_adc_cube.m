function [adc, meta] = simulate_mimo_adc_cube( ...
    cfg, scene, array, plan, noise)

%% ADC dimensions

dims = [cfg.Ns, cfg.Nrx, cfg.Nchirp];

adc = complex(zeros(dims));


%% Validate transmission plan

assert(isequal(size(plan.weight), ...
    [cfg.Nchirp, cfg.Ntx]));

assert(isequal(size(plan.chirp_time_s), ...
    [cfg.Nchirp, 1]));

assert(all(diff(plan.chirp_time_s) > 0));

assert(isequal(size(plan.start_freq_hz), ...
    [cfg.Nchirp, 1]));

assert(all(isfinite(plan.start_freq_hz)));

assert(all(plan.start_freq_hz > 0));

assert(isequal(array.tx_xyz_m, cfg.tx_xyz_m));

assert(isequal(array.rx_xyz_m, cfg.rx_xyz_m));


%% Fast-time axis

t = (0:cfg.Ns-1) / cfg.fs;


%% Target direction vectors

ux = cosd(scene.el_deg) .* cosd(scene.az_deg);

uy = cosd(scene.el_deg) .* sind(scene.az_deg);

uz = sind(scene.el_deg);

direction = [ux, uy, uz];


%% Spatial projection

projection = array.virtual_xyz_m * direction.';


%% Signal model

legacy = strcmp(cfg.signal_model, 'legacy');

assert(legacy || strcmp(cfg.signal_model, 'physical'));

if legacy

    assert(cfg.Ntx == 1);

    assert(strcmp(plan.mode, 'single'));

    assert(all(plan.weight == 1));

    assert(all(plan.start_freq_hz == cfg.fc));

end


%% Generate ADC signals

for k = 1:cfg.Nchirp

    active_tx = find(plan.weight(k, :) ~= 0);

    assert(isscalar(active_tx), ...
        "Phase 1 requires one active TX per chirp.");

    channels = find(array.tx_idx == active_tx);

    carrier = plan.start_freq_hz(k);

    chirp_time = plan.chirp_time_s(k);


    for q = 1:numel(scene.range_m)

        target_range = scene.range_m(q);

        velocity = scene.velocity_mps(q);

        amplitude = scene.amplitude(q);


        if legacy

            %% Legacy signal model

            tau = 2 * target_range / cfg.c;

            fb = cfg.S * tau;

            fd = 2 * velocity / cfg.lambda;

            fast_phase = 2*pi * fb * t;

            slow_phase = 2*pi * fd * ...
                (k - 1) * cfg.Tchirp;


            for rx = 1:cfg.Nrx

                spatial_phase = 2*pi/cfg.lambda * ...
                    (array.rx_xyz_m(rx, 2) * uy(q) + ...
                     array.rx_xyz_m(rx, 3) * uz(q));

                signal = amplitude * exp(1j * ...
                    (fast_phase + slow_phase + spatial_phase));

                adc(:, rx, k) = adc(:, rx, k) + signal.';

            end


        else

            %% Physical signal model
            % Stop-and-hop approximation

            current_range = target_range + ...
                velocity * chirp_time;

            tau = 2 * current_range / cfg.c;


            %% Dechirped phase

            phase = 2*pi * ...
                (cfg.S * tau * t + ...
                 carrier * tau - ...
                 cfg.S * tau^2 / 2);


            %% Virtual antenna spatial phase

            spatial_phase = ...
                (2*pi * carrier / cfg.c) * ...
                projection(channels, q);


            %% TX amplitude and phase weight

            gain = amplitude * ...
                plan.weight(k, active_tx);


            %% Accumulate received signal

            adc(:, :, k) = adc(:, :, k) + ...
                gain * exp(1j * ...
                (phase.' + spatial_phase.'));

        end

    end

end


%% Add receiver noise

if nargin >= 5 && ~isempty(noise)

    assert(isequal(size(noise), dims), ...
        "Noise dimensions must match ADC dimensions.");

    adc = adc + noise;

end


%% ADC metadata

meta.source = 'synthetic';

meta.mode = plan.mode;

meta.axis_order = {'sample', 'rx', 'chirp'};

meta.fs_hz = cfg.fs;

meta.fc_hz = cfg.fc;

meta.slope_hz_per_s = cfg.S;

meta.fast_time_s = t.';

meta.chirp_time_s = plan.chirp_time_s;

meta.start_freq_hz = plan.start_freq_hz;

meta.tx_weight = plan.weight;

meta.tx_xyz_m = array.tx_xyz_m;

meta.rx_xyz_m = array.rx_xyz_m;

end