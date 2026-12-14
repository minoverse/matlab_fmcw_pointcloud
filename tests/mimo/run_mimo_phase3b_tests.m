function T = run_mimo_phase3b_tests()

%% Configuration

c = mimo_config('comparison');

a = virtual_array(c.tx_xyz_m,c.rx_xyz_m);


%% Conventional DDMA

p = ddma_plan(c);


%% Four-band DDMA

q = p;

q.mode = 'ddma4';

q.shift_bins = [0 c.Nchirp/4];

k = (0:c.Nchirp-1).';

q.weight(:,2) = (1j).^k/sqrt(2);


%% Ground truth

gt = mimo_scene('static_off_axis');

V = [-18 -15 -12 -8 0 8 12 15 18].';

M = zeros(numel(V),3);


%% Reproducible noise

old = rng;

cleanup = onCleanup(@() rng(old));

rng(310,'twister');

dims = [c.Ns c.Nrx c.Nchirp];


%% Velocity sweep

for i = 1:numel(V)

    gt.velocity_mps = V(i);

    z = 0.1*(randn(dims) + ...
        1j*randn(dims))/sqrt(2);


    %% Conventional DDMA

    [x,m] = simulate_ddma_adc_cube( ...
        c,gt,a,p,z);

    rd = ddma_rd(x,m,c);

    [~,ind] = max(rd.power(:));

    [~,d] = ind2sub(size(rd.power),ind);

    M(i,1) = rd.velocity_mps(d);


    %% Empty-band DDMA

    [x,m] = simulate_ddma_adc_cube( ...
        c,gt,a,q,z);

    [M(i,2),M(i,3)] = ...
        ddma_resolve_ambiguity(x,m,c);

end


%% Result table

T = array2table([V M], ...
    'VariableNames', ...
    {'GT','DDMA2','DDMA4','Gap_dB'});

disp(T)


%% Accuracy validation

assert(all(abs(M(:,2)-V) ...
    <= c.velocity_bin_mps/2));

assert(all(M(:,3)>0));


%% Save results

folder = "output/mimo/phase3b";

if ~isfolder(folder)
    mkdir(folder);
end

writetable(T,fullfile(folder,"velocity.csv"));

disp('Phase 3B single-target PASS')

end