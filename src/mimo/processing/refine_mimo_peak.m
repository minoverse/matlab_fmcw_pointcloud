function [r,v,snap,Q] = ...
    refine_mimo_peak(x,m,c,r0,v0)

%% Configuration

M = c.Ns;
N = c.Nchirp;

t = (0:M-1).'/c.fs;

k = (0:N-1).';

df = m.start_freq_hz-c.fc;


%% Common fine search grid

dr = c.c/(2*(c.B+max(df)));

R = r0+(-2:2).'*dr/2;

V = v0+(-4:4)*c.velocity_bin_mps/4;


%% Fast-time window

a = pi*(0:M-1).'/(M-1);

w = sin(a).^2;


%% Complementary synthetic Hann windows

if any(df)

    W = [sin(a/2).^2 cos(a/2).^2];

    w = reshape( ...
        W(:,1+(df>0)),M,1,N);

end


%% Local range DFT

A = exp(-1j*4*pi*c.S/c.c*(R*t.'));

X = reshape( ...
    A*reshape(x.*w,M,[]), ...
    5,c.Nrx,N);


%% Carrier step phase alignment

H = exp(-1j*4*pi/c.c*(R*df.'));

X = X.*reshape(H,5,1,N);


%% Slow-time window

if strcmp(m.mode,'tdma')

    k = 2*floor(k/2);

end

h = 0.5-0.5*cos(2*pi*k/N);


%% Candidate Doppler phase

D = exp(-1j*4*pi/c.lambda* ...
    (m.chirp_time_s*V));


%% Virtual channel reconstruction

Z = complex(zeros(5,c.Nvirtual,9));


for tx = 1:2

    code = conj(m.tx_weight(:,tx));

    code = code/max(abs(code));

    ix = (tx-1)*c.Nrx+(1:c.Nrx);


    %% Local Doppler DFT

    U = reshape(X,[],N)* ...
        (D.*(h.*code));

    Z(:,ix,:) = reshape(U,5,c.Nrx,9);

end


%% Local power map

Q = squeeze(sum(abs(Z).^2,2));


%% Select one refined peak

[~,idx] = max(Q(:));

[i,j] = ind2sub(size(Q),idx);


%% Final estimates

r = R(i);

v = V(j);

snap = reshape(Z(i,:,j),[],1);

end