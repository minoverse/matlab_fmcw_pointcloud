function [out,cal] = run_mimo_phase2_tests(cal)

%% Configuration

cfg = mimo_config('comparison');

array = virtual_array( ...
    cfg.tx_xyz_m,cfg.rx_xyz_m);

plan = tx_plan(cfg,'tdma');

singleGT = mimo_scene('static_off_axis');


%% CFAR calibration

if nargin == 0

    [~,meta] = simulate_mimo_adc_cube( ...
        cfg,singleGT,array,plan,[]);

    cal = calibrate_tdma_cfar(cfg,meta);

end

assert(isequal(cal.cfg,cfg), ...
    'Recalibrate CFAR for this configuration.');

fprintf('alpha %.5f, Pfa %.3g (%d/%d)\n', ...
    cal.alpha,cal.pfa,cal.hits,cal.total);

assert(abs(cal.pfa/cfg.cfar.Pfa - 1) <= 0.5, ...
    'Check holdout Pfa.');


%% Reproducible ADC noise

old = rng;

restore = onCleanup(@() rng(old));

rng(42,'twister');

dims = [cfg.Ns cfg.Nrx cfg.Nchirp];

noise = 0.1*(randn(dims) + ...
    1j*randn(dims))/sqrt(2);


%% Doppler test cases

bins = [0 4 -4];


%% Run validation

for test = 1:4

    if test <= 3

        gt = singleGT;

        gt.velocity_mps = ...
            bins(test)*cfg.velocity_bin_mps;

    else

        gt = mimo_scene('comparison_two_targets');

    end


    %% ADC simulation

    [adc,meta] = simulate_mimo_adc_cube( ...
        cfg,gt,array,plan,noise);


    %% MIMO pipeline

    out = run_mimo_pipeline( ...
        adc,meta,cfg,cal.alpha);


    %% Dimension validation

    assert(isequal(size(out.rd.cube), ...
        [1000 8 32]));


    %% Ground truth matching

    p = out.cloud;

    used = false(height(p),1);

    for q = 1:numel(gt.range_m)

        i = find(~used ...
            & abs(p.range-gt.range_m(q)) ...
            <= cfg.range_resolution/2 ...
            & abs(p.radial_velocity-gt.velocity_mps(q)) ...
            <= cfg.velocity_bin_mps/2);

        assert(isscalar(i), ...
            'Expected one matching peak for each target.');

        used(i) = true;


        %% Print estimated parameters

        fprintf(['R %.2f, v %+.3f, ' ...
            'az %.3f -> %.3f, el %.3f\n'], ...
            p.range(i), ...
            p.radial_velocity(i), ...
            out.raw_az(i), ...
            p.azimuth(i), ...
            p.elevation(i));


        %% Angle accuracy

        err = abs(p.azimuth(i)-gt.az_deg(q));

        assert(err <= 0.5);

        assert(abs(p.elevation(i) ...
            - gt.el_deg(q)) <= 0.5);


        %% Compensation effectiveness

        if gt.velocity_mps(q) ~= 0

            assert(err < abs( ...
                out.raw_az(i)-gt.az_deg(q)));

        end

    end


    %% Extra detections

    fprintf('Case %d, unmatched peaks %d\n', ...
        test,nnz(~used));

end

disp('Phase 2 TDMA tests PASS');

end