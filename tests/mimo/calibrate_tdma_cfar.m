function cal = calibrate_tdma_cfar(cfg,meta)

%% Validate transmission mode

assert(strcmp(meta.mode,'tdma'));

%% Common MIMO CFAR calibration

cal = calibrate_mimo_cfar(cfg,meta);

end