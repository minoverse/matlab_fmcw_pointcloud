function [out,cal] = run_scf_validation(cal)

%% Configuration

c = mimo_config('comparison');

a = virtual_array( ...
    c.tx_xyz_m,c.rx_xyz_m);

[s,p] = scf_plan(c);

[s0,p0] = scf_plan(c,1);

g = mimo_scene('comparison_two_targets');


%% Reproducible noise

old = rng;

cleanup = onCleanup(@() rng(old));

rng(42,'twister');

dims = [c.Ns c.Nrx c.Nchirp];

z = 0.1*(randn(dims) + ...
    1j*randn(dims))/sqrt(2);


%% Single-block regression

[x,m] = simulate_ddma_adc_cube( ...
    s0,g,a,p0,z);

ref = ddma_rd(x,m,c);

one = scf_stage1(x,m,s0);

err = norm(one.cube(:)-ref.cube(:)) ...
    /norm(ref.cube(:));

assert(err<1e-10);

fprintf('One-block relative error %.3g\n',err);


%% SCF metadata

[~,m] = simulate_ddma_adc_cube( ...
    s,g,a,p,[]);


%% CFAR calibration

if nargin==0

    cal = calibrate_scf(s,m);

end

assert(isequal(cal.cfg,s));

assert(strcmp(cal.mode,'ddma_scf'));


%% Save calibration

folder = "output/mimo/ddma_scf";

if ~isfolder(folder)
    mkdir(folder);
end

save(fullfile(folder,"cal_v2.mat"),"cal");


%% Display Pfa

fprintf('alpha %.5f, Pfa %.3g, CI [%.3g %.3g]\n', ...
    cal.alpha,cal.pfa,cal.ci95);

if s.cfar.Pfa<cal.ci95(1) || ...
        s.cfar.Pfa>cal.ci95(2)

    warning('Target Pfa outside holdout CI');

end


%% Test scenarios

cases = [
    30.00    0
    30.04    0
    30.15    5
    30.15   -5
];


%% Run signal validation

for test = 1:5

    if test<=4

        g = mimo_scene('static_off_axis');

        g.range_m = cases(test,1);

        g.velocity_mps = cases(test,2);

    else

        g = mimo_scene('comparison_two_targets');

    end


    %% ADC generation

    [x,m] = simulate_ddma_adc_cube( ...
        s,g,a,p,z);


    %% Two-stage pipeline

    out = run_refined_mimo(x,m,s,cal);

    P = out.cloud;


    %% Ground truth validation

    for j=1:numel(g.range_m)

        r = g.range_m(j);

        v = g.velocity_mps(j);

        i = find( ...
            abs(out.stage1(:,1)-r) ...
            <= s.grid_m+1e-9 & ...
            abs(out.stage1(:,2)-v) ...
            <= s.velocity_bin_mps+1e-9);

        assert(isscalar(i), ...
            'Missing or duplicate Stage 1 match');


        %% Estimation accuracy

        assert(abs(P.range(i)-r)<=0.05);

        assert(abs(P.radial_velocity(i)-v)<=0.21);

        assert(abs(P.azimuth(i) ...
            - g.az_deg(j))<=0.5);

        assert(abs(P.elevation(i) ...
            - g.el_deg(j))<=0.5);


        %% Display result

        fprintf(['R %.3f -> %.3f, ' ...
            'v %+.3f -> %+.3f\n'], ...
            out.stage1(i,1),P.range(i), ...
            out.stage1(i,2),P.radial_velocity(i));

    end


    %% Extra peaks

    fprintf('Case %d, unmatched %d\n', ...
        test,height(P)-numel(g.range_m));

end


%% Save point cloud

writetable(P, ...
    fullfile(folder,"pointcloud_v2.csv"));

disp(P)

disp('Phase 4 signal checks PASS')

end