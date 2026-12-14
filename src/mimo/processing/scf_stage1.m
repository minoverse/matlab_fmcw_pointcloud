function rd = scf_stage1(x,m,s)

%% Configuration

N = s.Nchirp;
M = s.Ns;
K = s.blocks;
L = N/K;

assert(isequal(size(x),[M s.Nrx N]));


%% Validate metadata

p = ddma_plan(s);

assert(isequal(m.tx_weight,p.weight));

assert(isequal(m.chirp_time_s, ...
    p.chirp_time_s));

assert(isequal(m.start_freq_hz, ...
    s.fc+s.B*floor((0:N-1).'/L)));

assert(m.fs_hz==s.fs);

assert(m.slope_hz_per_s==s.S);


%% Range Hann window

w = 0.5-0.5*cos( ...
    2*pi*(0:M-1).'/(M-1));


%% Doppler window

u = 2*pi*(0:L-1)/L;

if K==1

    % Phase 3 regression

    h = 0.5-0.5*cos(u);

else

    % Periodic Blackman window

    h = 0.42-0.5*cos(u)+0.08*cos(2*u);

end


%% DDMA Doppler band indices

b = -N/4:N/4-1;

i = 1+N/2+b;

j = 1+mod(i-1+N/2,N);


%% Initialize detection map

rd.power = zeros(M/2,N/2);


%% Independent block processing

for k = 1:K

    id = (k-1)*L+(1:L);


    %% Range FFT

    X = fft(x(:,:,id).*w,K*M,1);


    %% Doppler FFT

    Y = fftshift(fft( ...
        X(1:M/2,:,:).*reshape(h,1,1,L), ...
        N,3),3);


    %% DDMA separation

    Z = cat(2,Y(:,:,i),Y(:,:,j));


    %% Noncoherent power accumulation

    rd.power = rd.power + ...
        squeeze(sum(abs(Z).^2,2));


    %% Single-block regression output

    if K==1
        rd.cube = Z;
    end

end


%% Physical axes

rd.range_m = (0:M/2-1)*s.grid_m;

rd.velocity_mps = b*s.velocity_bin_mps;

end