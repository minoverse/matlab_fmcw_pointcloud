function cal = calibrate_scf(s,m)

%% Preserve RNG

old = rng;

cleanup = onCleanup(@() rng(old));


%% Calibration configuration

dims = [s.Ns s.Nrx s.Nchirp];

F = 500;

[~,~,valid] = mimo_cfar_ratio( ...
    ones(s.Ns/2,s.Nchirp/2), ...
    s.cfar);

cal.total = F*nnz(valid);

k = round(cal.total*s.cfar.Pfa);

top = zeros(0,1);

hits = zeros(F,1);


%% Calibration and holdout

for pass=1:2

    rng(141+pass,'twister');

    for j=1:F

        %% Complex receiver noise

        z = (randn(dims) + ...
            1j*randn(dims))/sqrt(2);


        %% Stage 1 processing

        rd = scf_stage1(z,m,s);


        %% CFAR statistics

        q = mimo_cfar_ratio( ...
            rd.power,s.cfar);


        if pass==1

            top = maxk([top;q(valid)],k+1);

        else

            hits(j) = nnz(q(valid)>cal.alpha);

        end


        if mod(j,100)==0

            fprintf('SCF %d/2  %d/%d\n', ...
                pass,j,F);

        end

    end


    if pass==1

        cal.alpha = mean(top(k:k+1));

    end

end


%% Save calibration parameters

cal.mode = 'ddma_scf';

cal.cfg = s;

cal.frameHits = hits;

cal.hits = sum(hits);

cal.pfa = cal.hits/cal.total;


%% Approximate frame-level confidence interval

se = std(hits)/sqrt(F)/nnz(valid);

cal.ci95 = max(0, ...
    cal.pfa+[-1 1]*1.96*se);

end