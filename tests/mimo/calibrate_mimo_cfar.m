function cal = calibrate_mimo_cfar(cfg,meta)

%% Preserve RNG

old = rng;

restore = onCleanup(@() rng(old));


%% Calibration configuration

frames = 500;

dims = [cfg.Ns cfg.Nrx cfg.Nchirp];


%% Determine RD dimensions

rd = mimo_rd(zeros(dims),meta,cfg);

[~,~,valid] = mimo_cfar_ratio( ...
    ones(size(rd.power)),cfg.cfar);


%% Number of CUTs

total = frames * nnz(valid);

k = round(total * cfg.cfar.Pfa);

assert(k >= 1 && k < total);

top = zeros(0,1);

hits = zeros(frames,1);


%% Calibration and independent validation

for pass = 1:2

    seed = 141 + ...
        100*strcmp(meta.mode,'ddma') + pass;

    rng(seed,'twister');


    for i = 1:frames

        %% Complex Gaussian noise

        adc = (randn(dims) + ...
            1j*randn(dims))/sqrt(2);


        %% Mode-specific RD processing

        rd = mimo_rd(adc,meta,cfg);


        %% CFAR statistics

        ratio = mimo_cfar_ratio( ...
            rd.power,cfg.cfar);

        scores = ratio(valid);


        %% Calibration or holdout

        if pass == 1

            top = maxk([top; scores],k+1);

        else

            hits(i) = nnz(scores > cal.alpha);

        end


        %% Progress

        if mod(i,100) == 0

            fprintf('CFAR pass %d/2, frame %d/%d\n', ...
                pass,i,frames);

        end

    end


    %% Estimate threshold coefficient

    if pass == 1

        cal.alpha = mean(top(k:k+1));

    end

end


%% Calibration results

cal.cfg = cfg;

cal.mode = meta.mode;

cal.hits = sum(hits);

cal.total = total;

cal.pfa = cal.hits / total;

end