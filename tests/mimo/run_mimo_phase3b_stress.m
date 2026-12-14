function [T,C] = run_mimo_phase3b_stress()

%% Configuration

c = mimo_config('comparison');

a = virtual_array(c.tx_xyz_m,c.rx_xyz_m);


%% Four-band DDMA configuration

q = ddma_plan(c);

q.mode = 'ddma4';

q.shift_bins = [0 c.Nchirp/4];

k = (0:c.Nchirp-1).';

q.weight(:,2) = (1j).^k/sqrt(2);


%% Random generator

old = rng;

cleanup = onCleanup(@() rng(old));

rng(311,'twister');


%% Velocity and SNR conditions

V = [-18 -15 -12 -8 0 8 12 15 18];

S = [20;-25;-35;-40];

hits = zeros(size(S));

g = mimo_scene('static_off_axis');


%% SNR sweep

for i = 1:numel(V)

    g.velocity_mps = V(i);

    [x,m] = simulate_ddma_adc_cube( ...
        c,g,a,q,[]);


    for t = 1:10

        z = (randn(size(x)) + ...
            1j*randn(size(x)))/sqrt(2);


        for j = 1:numel(S)

            noisy = x + 10^(-S(j)/20)*z;

            v = ddma_resolve_ambiguity( ...
                noisy,m,c);

            hits(j) = hits(j) + ...
                (abs(v-V(i)) ...
                <= c.velocity_bin_mps/2);

        end

    end

    fprintf('Velocity sweep %d/%d\n', ...
        i,numel(V));

end


%% Success rate

total = 10*numel(V);

T = table( ...
    S,hits,repmat(total,size(S)),hits/total, ...
    'VariableNames', ...
    {'SNR_dB','Hits','Trials','SuccessRate'});


%% Two-target collision experiment
% Same range and angle
% Doppler separation = 16 bins

g.range_m = [30;30];

g.velocity_mps = ...
    [-8;8]*c.velocity_bin_mps;

g.az_deg = [0;0];

g.el_deg = [0;0];

g.amplitude = [1;1];


%% Generate collision scene

[x,m] = simulate_ddma_adc_cube( ...
    c,g,a,q,[]);

B = zeros(10,2);


%% Repeat collision experiment

for t = 1:10

    z = (randn(size(x)) + ...
        1j*randn(size(x)))/sqrt(2);

    [B(t,1),B(t,2)] = ...
        ddma_resolve_ambiguity(x+0.1*z,m,c);

end


%% Collision result

C = array2table(B, ...
    'VariableNames', ...
    {'Selected_mps','Gap_dB'});


%% Save numerical results

folder = "output/mimo/phase3b";

if ~isfolder(folder)
    mkdir(folder);
end

writetable(T, ...
    fullfile(folder,"snr_sweep.csv"));

writetable(C, ...
    fullfile(folder,"collision.csv"));


%% Display results

disp(T)

disp(C)

end