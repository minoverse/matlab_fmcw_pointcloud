function [R,C] = run_mimo_comparison(ct,cdma,cs,preview)

%% Execution mode

if nargin<4
    preview = true;
end

assert(islogical(preview) && isscalar(preview));

C = mimo_comparison_config(preview);

if ~isfolder(C.root)
    mkdir(C.root);
end

%% Preserve random generator state

old = rng;

restore = onCleanup(@()rng(old));

%% Radar configuration

c = mimo_config('comparison');

[s,p] = scf_plan(c);

a = virtual_array(c.tx_xyz_m,c.rx_xyz_m);

cfg = {c,c,s};

cal = {ct,cdma,cs};

C.alpha = [ct.alpha cdma.alpha cs.alpha];

%% Code version information

C.code = { ...
    fileread(which('run_mimo_comparison')), ...
    fileread(which('mimo_match_targets')), ...
    fileread(which('run_refined_mimo'))};

%% Calibration validation

assert(all([ct.total cdma.total cs.total] ...
    ==10780000));

%% Matching regression tests

assert(isequal( ...
    mimo_match_targets( ...
    [30 1;30 -1], ...
    [30 -1;30 1],C.gate),[2;1]));

assert(nnz( ...
    mimo_match_targets( ...
    [30 0],[30 -.3;30 .3],C.gate))==1);

assert(isequal( ...
    mimo_match_targets( ...
    zeros(0,2),[30 0],C.gate),0));

%% Allocate experiment results

R = cell(size(C.Q,1),1);

%% Scenario loop

for j = 1:numel(R)

    q = C.Q(j,:);

    file = fullfile(C.root, ...
        sprintf('case_%02d.mat',j));

    %% Resume completed experiments

    if isfile(file)

        d = load(file);

        assert(isequaln(d.C,C) && ...
            isequaln(d.cal,cal), ...
            'Change output folder');

        R{j} = d.u;

        continue

    end

    n = q(4);

    %% Ground truth
    % Range, velocity, azimuth, elevation, amplitude

    G = [q(5:6) 15 -8 1];

    if isfinite(q(7))

        G(1,4) = 10;

        G(2,:) = [q(7:8) -20 -8 .7];

    end

    g = struct( ...
        'range_m',G(:,1), ...
        'velocity_mps',G(:,2), ...
        'az_deg',G(:,3), ...
        'el_deg',G(:,4), ...
        'amplitude',G(:,5));

    %% Generate noiseless ADC

    [x{1},m{1}] = simulate_mimo_adc_cube( ...
        c,g,a,tx_plan(c,'tdma'),[]);

    [x{2},m{2}] = simulate_ddma_adc_cube( ...
        c,g,a,ddma_plan(c),[]);

    [x{3},m{3}] = simulate_ddma_adc_cube( ...
        s,g,a,p,[]);

    %% Equal per-TX power experiment

    if q(1)==3 && q(2)==1

        x{2} = sqrt(2)*x{2};

        x{3} = sqrt(2)*x{3};

    end

    %% Allocate trial-level results

    u = struct;

    u.G = G;

    % Error dimensions
    % trial x target x metric x mode
    %
    % 1 Stage 1 range
    % 2 Stage 1 velocity
    % 3 Stage 2 range
    % 4 Stage 2 velocity
    % 5 Azimuth
    % 6 Elevation

    u.E = nan(n,size(G,1),6,3);

    u.extra = zeros(n,3);

    u.post = nan(1,3);

    %% Reference post-processing SNR estimate

    if ismember(q(1),[2 3])

        rng(923,'twister');

        z0 = noise(size(x{1}));

        for b = 1:3

            S = powerMap( ...
                x{b},m{b},cfg{b});

            N = powerMap( ...
                z0,m{b},cfg{b});

            u.post(b) = q(3) + ...
                10*log10(max(S(:))/mean(N(:)));

        end

    end

    %% Monte Carlo trials

    for t = 1:n

        %% Same noise realization for all modes

        rng(C.seed+t,'twister');

        z = 10^(-q(3)/20)*noise(size(x{1}));

        for b = 1:3

            %% Common pipeline

            o = run_refined_mimo( ...
                x{b}+z,m{b},cfg{b},cal{b});

            P = o.cloud;

            %% Stage 1 GT matching

            idx = mimo_match_targets( ...
                o.stage1,G(:,1:2),C.gate);

            %% Unmatched peaks

            u.extra(t,b) = height(P)-nnz(idx);

            %% Matched target errors

            for h = find(idx>0).'

                i = idx(h);

                e = [ ...
                    o.stage1(i,:)-G(h,1:2), ...
                    P.range(i)-G(h,1), ...
                    P.radial_velocity(i)-G(h,2), ...
                    P.azimuth(i)-G(h,3), ...
                    P.elevation(i)-G(h,4)];

                u.E(t,h,:,b) = reshape(e,1,1,6);

            end

            %% Store representative point cloud

            if t==1

                u.cloud{b} = P;

            end

        end

    end

    %% Save completed scenario

    R{j} = u;

    tmp = fullfile(C.root,"pending.mat");

    save(tmp,"C","cal","u");

    movefile(tmp,file,'f');

    %% Progress

    fprintf('%d/%d %s x=%g\n', ...
        j,numel(R),C.tags(q(1)),q(2));

end

end


%% Complex Gaussian noise

function z = noise(sz)

z = (randn(sz)+1j*randn(sz))/sqrt(2);

end


%% Mode-specific RD power

function P = powerMap(x,m,c)

if isfield(c,'blocks')

    rd = scf_stage1(x,m,c);

else

    rd = mimo_rd(x,m,c);

end

P = rd.power;

end