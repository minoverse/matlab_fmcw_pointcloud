function rd = mimo_rd(adc,meta,cfg)

%% Select waveform processing module

switch meta.mode

    case 'tdma'

        rd = tdma_rd(adc,meta,cfg);


    case 'ddma'

        rd = ddma_rd(adc,meta,cfg);


    otherwise

        error('Unsupported MIMO mode.');

end

end