function run_mimo_phase1_tests(golden_path)

%% Initialize paths

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));

previous_path = path;
previous_rng = rng;

cleanup = onCleanup(@() restore_state( ...
    previous_path, previous_rng));

addpath(genpath(fullfile(root, 'src')));


%% Legacy configuration

base = radar_config();

scene = mimo_scene('legacy_two_targets');


%% V0a - Legacy compatibility

for snr_db = [Inf, 20]

    rng(42, 'twister');

    [reference_adc, ~, noise] = ...
        simulate_adc_cube_process(base, snr_db);

    legacy_adc = make_adc( ...
        'v0a', scene, 'single', noise);


    %% ADC validation

    assert(isequal(size(legacy_adc), [1000 4 64]));

    assert(relative_error(legacy_adc, reference_adc) ...
        <= 1e-10, 'V0a ADC mismatch');


    %% Dense pipeline validation

    expected = dense_result(reference_adc, base);

    actual = dense_result(legacy_adc, base);

    assert(relative_error( ...
        actual.range_fft, expected.range_fft) <= 1e-10);

    assert(relative_error( ...
        actual.power, expected.power) <= 1e-10);

    assert(isequal(actual.detections, ...
        expected.detections));

    assert(isequal(actual.peaks, expected.peaks));

    assert(isequal(actual.az, expected.az));

    assert(isequal(actual.el, expected.el));

    assert(isequaln(actual.cloud, expected.cloud));


    %% Generate golden reference

    if isfinite(snr_db)

        golden.seed = 42;

        golden.generator = 'twister';

        golden.snr_db = snr_db;

        golden.legacy_cfg = base;

        golden.pointcloud = expected.cloud;

        golden.peaks = expected.peaks;

        indices = sub2ind( ...
            size(expected.power), ...
            expected.peaks(:, 1), ...
            expected.peaks(:, 2));

        golden.peak_power = expected.power(indices);

        golden.matlab_version = version;

        golden.reference_commit = ...
            '7e894f713eb2681f458a9b8b2759a59e09e54b0f';

    end

end

disp('V0a PASS');


%% V0b - Physical signal model

reference_adc = simulate_adc_cube_process(base, Inf);

physical_adc = make_adc( ...
    'v0b', scene, 'single', []);

reference = dense_result(reference_adc, base);

physical = dense_result(physical_adc, base);


for q = 1:numel(scene.range_m)

    r = round(scene.range_m(q) / ...
        base.range_resolution) + 1;

    i = find(reference.peaks(:, 1) == r);

    j = find(physical.peaks(:, 1) == r);

    assert(~isempty(i) && ~isempty(j));


    %% Select strongest peak

    [~, a] = max(reference.power( ...
        r, reference.peaks(i, 2)));

    [~, b] = max(physical.power( ...
        r, physical.peaks(j, 2)));

    i = i(a);

    j = j(b);

    d0 = reference.peaks(i, 2);

    d1 = physical.peaks(j, 2);


    %% Doppler validation

    assert(abs(d1 - d0) <= 1);


    %% Peak power validation

    power_difference = 10*log10( ...
        physical.power(r, d1) / ...
        reference.power(r, d0));

    assert(abs(power_difference) <= 1);


    %% Angle validation

    assert(reference.az(i) == physical.az(j));

    assert(reference.el(i) == physical.el(j));

end

disp('V0b PASS');


%% V1 - TDMA virtual array validation

test_v1();

disp('V1 PASS');


%% Golden data validation

if nargin == 1

    if isfile(golden_path)

        saved = load(golden_path, 'golden');

        baseline = saved.golden;

        assert(isequal( ...
            baseline.legacy_cfg, golden.legacy_cfg));

        assert(baseline.seed == golden.seed);

        assert(baseline.snr_db == golden.snr_db);

        assert(strcmp( ...
            baseline.generator, golden.generator));

        assert(isequal(baseline.peaks, golden.peaks));

        assert(relative_error( ...
            golden.peak_power, baseline.peak_power) ...
            <= 1e-10);

        assert(isequal( ...
            baseline.pointcloud.Properties.VariableNames, ...
            golden.pointcloud.Properties.VariableNames));

        values = golden.pointcloud{:,:};

        reference_values = baseline.pointcloud{:,:};

        assert(isequal( ...
            size(values), size(reference_values)));

        difference = abs(values - reference_values);

        both_nan = isnan(values) & isnan(reference_values);

        assert(all(difference <= 1e-9 | both_nan, 'all'));

        disp('Golden regression PASS');

    else

        save(golden_path, 'golden');

        disp('Golden data saved');

    end

end

end


%% Generate ADC cube

function [adc, meta] = make_adc( ...
    profile, scene, mode, noise)

cfg = mimo_config(profile);

array = virtual_array( ...
    cfg.tx_xyz_m, cfg.rx_xyz_m);

plan = tx_plan(cfg, mode);

[adc, meta] = simulate_mimo_adc_cube( ...
    cfg, scene, array, plan, noise);

end


%% Existing Dense DSP pipeline

function out = dense_result(adc, cfg)

[out.range_fft, ranges] = ...
    range_fft_process(adc, cfg);

[rd, out.power, speeds] = ...
    doppler_fft_process(out.range_fft, cfg, false);

[~, noise, r, d] = ...
    cfar2d_process(out.power, cfg.cfar);

out.detections = [r(:), d(:)];

[r, d] = peak_grouping_process(out.power, r, d);

out.peaks = [r(:), d(:)];

[out.az, out.el, snr] = ...
    aoa_fft_process(rd, out.power, noise, r, d, cfg);

out.cloud = build_pointcloud_process( ...
    r, d, ranges, speeds, ...
    out.az, out.el, snr);

end


%% Relative error

function error_value = relative_error(a, b)

error_value = norm(a(:) - b(:)) / norm(b(:));

end


%% TDMA validation

function test_v1()

cfg = mimo_config('comparison');


%% Configuration validation

assert(cfg.Ntx == 2);

assert(cfg.Nrx == 4);

assert(cfg.Nvirtual == 8);

assert(cfg.Ns == 2000);

assert(cfg.Nchirp == 64);

assert(cfg.chirps_per_tx == 32);

assert(abs(cfg.range_resolution - 0.15) < 1e-12);

assert(abs(cfg.tx_interval_s - 100e-6) < 1e-12);

assert(abs(cfg.frame_time_s - 3.2e-3) < 1e-12);

assert(abs(cfg.vmax_mps - 9.74025974026) < 1e-8);

assert(abs(cfg.velocity_bin_mps - 0.608766233766) ...
    < 1e-8);


%% Virtual array validation

array = virtual_array( ...
    cfg.tx_xyz_m, cfg.rx_xyz_m);

assert(isequal(array.tx_idx.', ...
    [1 1 1 1 2 2 2 2]));

assert(isequal(array.rx_idx.', ...
    [1 2 3 4 1 2 3 4]));

yz = [
    0 0;
    1 0;
    0 1;
    1 1;
    2 0;
    3 0;
    2 1;
    3 1
];

position_error = abs( ...
    array.virtual_xyz_m(:, 2:3) / cfg.d_az - yz);

assert(max(position_error, [], 'all') < 1e-12);


%% Static target test cases

cases = {
    'static_boresight'
    'static_off_axis'
};

expected_bins = [
    65 65;
    56 81
];


for n = 1:numel(cases)

    scene = mimo_scene(cases{n});

    [adc, meta] = make_adc( ...
        'comparison', scene, 'tdma', []);


    %% ADC and metadata validation

    assert(isequal(size(adc), [2000 4 64]));

    assert(strcmp(meta.mode, 'tdma'));

    assert(isequal(meta.chirp_time_s, ...
        (0:63).' * cfg.PRI));

    assert(isequal(meta.start_freq_hz, ...
        repmat(cfg.fc, 64, 1)));

    assert(meta.fs_hz == cfg.fs);


    %% Range FFT

    [range_fft, ranges] = ...
        range_fft_process(adc, cfg);

    range_fft = range_fft(1:numel(ranges), :, :);

    snapshot = complex(zeros(8, 1));


    %% Separate TDMA channels

    for tx = 1:2

        slots = tx:2:64;

        assert(all(meta.tx_weight(slots, tx) == 1));

        assert(all(meta.tx_weight(slots, 3-tx) == 0));


        %% Doppler FFT per TX

        rd = fft(range_fft(:, :, slots), [], 3);

        rd = fftshift(rd, 3);


        %% Peak detection

        power = sum(abs(rd).^2, 2);

        power = reshape(power, numel(ranges), 32);

        [~, idx] = max(power(:));

        [r, d] = ind2sub(size(power), idx);

        assert(r == 201);

        assert(d == 17);


        %% Extract virtual channels

        channels = (tx-1)*4 + (1:4);

        snapshot(channels) = ...
            reshape(rd(r, :, d), 4, 1);

    end


    %% Normalize virtual array snapshot

    snapshot = snapshot / snapshot(1);


    %% Theoretical spatial phase

    direction = [
        cosd(scene.el_deg) * sind(scene.az_deg);
        sind(scene.el_deg)
    ];

    expected = exp(1j*pi * yz * direction);


    %% Phase and amplitude validation

    phase_error = abs(angle( ...
        snapshot .* conj(expected)));

    amplitude_error = abs(abs(snapshot) - 1);

    assert(max(phase_error) <= 1e-8);

    assert(max(amplitude_error) <= 1e-10);


    %% Arrange 4 x 2 virtual array

    grid = [
        snapshot([1 2 5 6]).';
        snapshot([3 4 7 8]).'
    ];


    %% Angle FFT

    spectrum = fft2(grid, 128, 128);

    spectrum = abs(fftshift(spectrum));

    [~, idx] = max(spectrum(:));

    [el, az] = ind2sub(size(spectrum), idx);

    assert(isequal([el az], expected_bins(n, :)));


    %% Estimate angles

    elevation = asind((el - 65) / 64);

    azimuth = asind( ...
        (az - 65) / 64 / cosd(elevation));

    assert(abs(elevation - scene.el_deg) <= 0.5);

    assert(abs(azimuth - scene.az_deg) <= 0.5);


    %% Print validation results

    fprintf(['%s: range %.2f m, Doppler bin %d, ' ...
        'az %.3f deg, el %.3f deg\n'], ...
        cases{n}, ranges(r), d, azimuth, elevation);

end

end


%% Restore MATLAB environment

function restore_state(previous_path, previous_rng)

path(previous_path);

rng(previous_rng);

end