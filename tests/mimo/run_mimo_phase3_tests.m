function [out,cal] = run_mimo_phase3_tests(cal)

%% Configuration

cfg = mimo_config('comparison');

array = virtual_array( ...
    cfg.tx_xyz_m,cfg.rx_xyz_m);

plan = ddma_plan(cfg);

gt0 = mimo_scene('static_off_axis');


%% Generate metadata

[~,meta] = simulate_ddma_adc_cube( ...
    cfg,gt0,array,plan,[]);


%% Total transmitted energy

assert(all(abs( ...
    sum(abs(plan.weight).^2,2)-1) < 1e-12));


%% TX separation validation

check_separation(cfg,meta);


%% CFAR calibration

if nargin == 0

    cal = calibrate_mimo_cfar(cfg,meta);

end

assert(isfield(cal,'mode') && ...
    strcmp(cal.mode,'ddma') && ...
    isequal(cal.cfg,cfg));

fprintf('DDMA alpha %.5f, Pfa %.3g (%d/%d)\n', ...
    cal.alpha,cal.pfa,cal.hits,cal.total);

assert(abs(cal.pfa/cfg.cfar.Pfa-1) <= 0.5);


%% Reproducible receiver noise

old = rng;

restore = onCleanup(@() rng(old));

rng(42,'twister');

dims = [cfg.Ns cfg.Nrx cfg.Nchirp];

noise = 0.1*(randn(dims) + ...
    1j*randn(dims))/sqrt(2);


%% Target velocities

speeds = [ ...
    0 ...
    4*cfg.velocity_bin_mps ...
    -4*cfg.velocity_bin_mps ...
    5 ...
    -5 ...
    ];


%% Run validation cases

for test = 1:numel(speeds)+1

    if test <= numel(speeds)

        gt = gt0;

        gt.velocity_mps = speeds(test);

    else

        gt = mimo_scene('comparison_two_targets');

    end


    %% ADC simulation

    [adc,meta] = simulate_ddma_adc_cube( ...
        cfg,gt,array,plan,noise);


    %% Common MIMO pipeline

    out = run_mimo_pipeline( ...
        adc,meta,cfg,cal.alpha);


    %% Validate dimensions and TX timing

    assert(isequal(size(out.rd.cube), ...
        [1000 8 32]));

    assert(all(out.rd.delay_s == 0));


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
            'Expected one matching peak.');

        used(i) = true;


        %% Print estimates

        fprintf(['R %.2f, v %+.3f, ' ...
            'az %.3f, el %.3f\n'], ...
            p.range(i), ...
            p.radial_velocity(i), ...
            p.azimuth(i), ...
            p.elevation(i));


        %% Validate angular accuracy

        assert(abs(p.azimuth(i) ...
            - gt.az_deg(q)) <= 0.5);

        assert(abs(p.elevation(i) ...
            - gt.el_deg(q)) <= 0.5);

    end


    %% Extra detections

    fprintf('Case %d, unmatched peaks %d\n', ...
        test,nnz(~used));

end

disp('Phase 3 DDMA tests PASS');

end


%% TX separation unit test

function check_separation(cfg,meta)

k = 0:cfg.Nchirp-1;

t = (0:cfg.Ns-1).';


%% Known range FFT bin

tone = exp(1j*2*pi*200*t/cfg.Ns);


%% Inject each TX independently

for tx = 1:2

    for b = [-4 0 4]

        %% Independent reference signal

        code = exp( ...
            1j*2*pi*b*k/cfg.Nchirp) ...
            .* (-1).^((tx-1)*k);


        %% Generate ADC test signal

        adc = repmat(tone, ...
            [1 cfg.Nrx cfg.Nchirp]) ...
            .* reshape(code,1,1,[]);


        %% DDMA processing

        rd = ddma_rd(adc,meta,cfg);


        %% Find strongest RD cell

        [~,idx] = max(rd.power(:));

        [r,d] = ind2sub( ...
            size(rd.power),idx);


        %% Expected range and Doppler

        assert(r == 201);

        assert(d == 17+b);


        %% TX leakage measurement

        energy = reshape( ...
            abs(rd.cube(r,:,d)).^2, ...
            cfg.Nrx,2);

        E = sum(energy,1);


        %% Validate TX isolation

        assert(E(tx) > 0);

        assert(E(3-tx)/E(tx) < 1e-10);

    end

end

disp('DDMA TX separation PASS');

end