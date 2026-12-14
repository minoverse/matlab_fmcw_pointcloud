function [v,gap] = ddma_resolve_ambiguity(adc,meta,c)

%% Reference: TI TIDEP-01027 Section 2.4.8
% Single dominant target experiment

N = c.Nchirp;
L = N/4;

assert(strcmp(meta.mode,'ddma4'));
assert(mod(N,4)==0);


%% Validate TX phase coding

k = (0:N-1).';

expected = [ones(N,1) (1j).^k]/sqrt(2);

assert(norm(meta.tx_weight-expected,'fro')<1e-10);


%% Range FFT

[X,r] = range_fft_process(adc,c);


%% Full Doppler FFT

c.Tchirp = c.PRI;

[~,P,axisV] = doppler_fft_process( ...
    X(1:numel(r),:,:),c,false);


%% DDMA hypothesis score

score = P + circshift(P,-L,2);


%% Select strongest hypothesis

[~,i] = max(score(:));

[row,d] = ind2sub(size(score),i);


%% Resolve physical velocity

v = axisV(d);


%% Hypothesis separation margin

idx = 1+mod(d-1+L*(1:3),N);

gap = 10*log10( ...
    score(row,d)/max(realmin,max(score(row,idx))));

end