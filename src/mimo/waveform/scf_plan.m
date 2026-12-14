function [s,p] = scf_plan(c,K)

%% Number of frequency blocks

if nargin<2
    K=2;
end

assert(c.Ntx==2);
assert(c.Nchirp==64);
assert(any(K==[1 2]));


%% Preserve original configuration

s = c;

s.blocks = K;

s.total_B = c.B;


%% Subband configuration

s.B = c.B/K;

s.S = s.B/s.Tchirp;


%% Range parameters

s.range_resolution = s.c/(2*s.B);

s.grid_m = s.c/(2*s.total_B);

s.method = 'scf_two_stage_v1';


%% Reuse DDMA phase coding

p = ddma_plan(s);


%% Carrier frequency schedule

q = floor((0:s.Nchirp-1).' ...
    /(s.Nchirp/K));

p.start_freq_hz = s.fc+s.B*q;

end