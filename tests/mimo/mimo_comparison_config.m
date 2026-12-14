function C = mimo_comparison_config(preview)

%% Common configuration

c = mimo_config('comparison');

C.mode = ["TDMA","DDMA","DDMA+SCF"];

C.gate = [c.range_resolution ...
          c.velocity_bin_mps];

C.root = "output/mimo/phase5/final";

C.seed = 64000;

%% Experiment matrix
% Columns
% Test ID, X, input SNR, trials, R1, v1, R2, v2

%% 5A - Baseline

Q = [1 0 20 30 30 3 45 -2];

%% 5B - SNR sweep

for x = -46:-34

    Q(end+1,:) = ...
        [2 x x 100 30 3 NaN NaN];

end

%% 5C - Equal TX power
% x = 0 : equal total energy
% x = 1 : equal per-TX power

%% 5D - On-grid and off-grid
% x = 0 : 30.00 m
% x = 1 : 30.04 m

for x = 0:1

    Q(end+1,:) = ...
        [3 x -40 30 30 3 NaN NaN];

    Q(end+1,:) = ...
        [4 x 20 30 30+0.04*x 0 NaN NaN];

end

%% 5E - Range separation

for x = [0.15 0.225 0.30 0.45 0.60 0.75 0.90]

    Q(end+1,:) = ...
        [5 x 20 100 30 0 30+x 0];

end

%% 5F - Velocity separation

for x = 0.6:0.3:3.6

    Q(end+1,:) = ...
        [6 x 20 100 30 -x/2 30 x/2];

end

%% 5G - Range-velocity coupling

for x = -5:5

    Q(end+1,:) = ...
        [7 x 20 30 30.04 x NaN NaN];

end

%% 5G - Noise-free on-grid verification

for x = [-4 0 4]*c.velocity_bin_mps

    Q(end+1,:) = ...
        [8 x Inf 1 30 x NaN NaN];

end

%% Noise-free off-grid verification

Q(end+1,:) = ...
    [8 0 Inf 1 30.04 0 NaN NaN];

%% Preview mode

if preview

    C.root = "output/mimo/phase5/preview";

    Q(:,4) = 1;

end

%% Export

C.Q = Q;

C.tags = ["5A","5B","5C","5D", ...
          "5E","5F","5G","5G_clean"];

end