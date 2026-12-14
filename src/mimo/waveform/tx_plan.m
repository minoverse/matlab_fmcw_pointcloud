function plan = tx_plan(cfg, mode)

%% Chirp index

k = (0:cfg.Nchirp-1).';


%% TX scheduling

switch mode

    case 'single'

        assert(cfg.Ntx == 1);

        plan.weight = ones(cfg.Nchirp, 1);

    case 'tdma'

        assert(cfg.Ntx == 2);

        assert(mod(cfg.Nchirp, cfg.Ntx) == 0);

        plan.weight = zeros(cfg.Nchirp, cfg.Ntx);

        for chirp = 1:cfg.Nchirp

            tx = mod(chirp - 1, cfg.Ntx) + 1;

            plan.weight(chirp, tx) = 1;

        end

    otherwise

        error("Unsupported transmission mode.");

end


%% Chirp timing

plan.chirp_time_s = k * cfg.PRI;


%% Carrier frequency schedule

plan.start_freq_hz = repmat(cfg.fc, cfg.Nchirp, 1);


%% Transmission mode

plan.mode = mode;

end