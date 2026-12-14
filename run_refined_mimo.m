function out = run_refined_mimo(x,m,c,cal)

%% Validate calibration

assert(isequal(cal.cfg,c));


%% Stage 1 processing

if isfield(c,'blocks')

    assert(strcmp(cal.mode,'ddma_scf'));

    rd = scf_stage1(x,m,c);

else

    assert(~isfield(cal,'mode') || ...
        strcmp(cal.mode,m.mode));

    rd = mimo_rd(x,m,c);

end


%% Common CFAR detection

[ratio,~,ok] = mimo_cfar_ratio( ...
    rd.power,c.cfar);

[r,d] = find(ok & ratio>cal.alpha);


%% Peak grouping

[r,d] = peak_grouping_process( ...
    rd.power,r,d);


%% Virtual array

a = virtual_array( ...
    m.tx_xyz_m,m.rx_xyz_m);


%% Allocate result

n = numel(r);

B = zeros(n,7);


%% Stage 2 refinement

for i=1:n

    r0 = rd.range_m(r(i));

    v0 = rd.velocity_mps(d(i));


    %% Fine range and velocity estimation

    [R,V,z] = refine_mimo_peak( ...
        x,m,c,r0,v0);


    %% Angle estimation

    [az,el] = mimo_aoa(z,a,c);


    %% Save estimates

    B(i,:) = [ ...
        r0 ...
        v0 ...
        R ...
        V ...
        az ...
        el ...
        10*log10(ratio(r(i),d(i))) ...
        ];

end


%% Store Stage 1 results

out.stage1 = B(:,1:2);

out.peaks = [r(:) d(:)];


%% Generate point cloud

out.cloud = build_pointcloud_process( ...
    1:n,1:n, ...
    B(:,3),B(:,4), ...
    B(:,5),B(:,6),B(:,7));


%% Stage 2 must not create new detections

assert(height(out.cloud)==size(out.stage1,1));

end