function [adc,meta] = simulate_ddma_adc_cube( ...
    cfg,scene,array,plan,noise)

%% Validate configuration

assert(any(strcmp(plan.mode, ...
    {'ddma','ddma4','ddma_scf'})));
assert(cfg.Ntx == 2);

assert(all(plan.weight(:) ~= 0));


%% Initialize ADC frame

adc = complex(zeros( ...
    cfg.Ns,cfg.Nrx,cfg.Nchirp));


%% Generate individual TX contributions

for tx = 1:cfg.Ntx

    one = plan;

    one.weight(:) = 0;

    one.weight(:,tx) = plan.weight(:,tx);


    %% Reuse Phase 1 physical simulator

    [part,meta] = simulate_mimo_adc_cube( ...
        cfg,scene,array,one,[]);


    %% Superposition

    adc = adc + part;

end


%% Restore complete DDMA metadata

meta.tx_weight = plan.weight;


%% Add receiver noise once

if nargin >= 5 && ~isempty(noise)

    assert(isequal(size(noise),size(adc)));

    adc = adc + noise;

end

end