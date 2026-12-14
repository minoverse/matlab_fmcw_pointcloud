FMCW MIMO RADAR | SYSTEM ARCHITECTURE (TDMA / DDMA / TDMA+SCF)

                    +---------------------------------------------+
                    |                SYNTHETIC ADC                |
                    |       Scene, waveform, TX/RX geometry       |
                    |          SCF: carrier step plan f_q         |
                    +---------------------------------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |         Complex ADC frame + metadata        |
                    |             [sample, RX, chirp]             |
                    +---------------------------------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |                  Range FFT                  |
                    |           per chirp, coarse range           |
                    +---------------------------------------------+
                                           |
             +-----------------------------+-----------------------------+
             |                             |                             |
             v                             v                             v
+-------------------------+   +-------------------------+   +-------------------------+
| TDMA                    |   | DDMA                    |   | TDMA+SCF                |
|                         |   |                         |   |                         |
| Split TX time slots     |   | Doppler FFT             |   | Split TX time slots     |
| Doppler FFT per TX      |   | Separate coded bands    |   | Align step phase        |
|                         |   | Align Doppler bins      |   | Remove v-induced phase  |
|                         |   |                         |   | Synthetic range FFT     |
|                         |   |                         |   | Doppler FFT per TX      |
+-------------------------+   +-------------------------+   +-------------------------+
             |                             |                             |
             +-----------------------------+-----------------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |          Complex range-Doppler cube         |
                    |      [range, virtual channel, Doppler]      |
                    |          SCF: synthetic range axis          |
                    +---------------------------------------------+
                                           |
                     +---------------------+---------------------+
                     |                                           |
                     v                                           v
   +-----------------------------------+       +-----------------------------------+
   | DETECTION PATH                    |       | COMPLEX CHANNELS                  |
   | Sum channel power                 |       | Retain amplitude and phase        |
   | 2D CA-CFAR, peak grouping         |       | for each TX/RX pair               |
   | alpha matched to channel count    |       |                                   |
   +-----------------------------------+       +-----------------------------------+
                     |                                           |
                     +---------------------+---------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |    Extract snapshot at each detected peak   |
                    |    Apply mode-specific phase compensation   |
                    |        Estimate azimuth and elevation       |
                    +---------------------------------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |        3D POINT CLOUD (one per mode)        |
                    |          [x, y, z, radial velocity]         |
                    +---------------------------------------------+
                                           |
                                           v
                    +---------------------------------------------+
                    |             SYNTHETIC VALIDATION            |
                    |        Match points to known targets        |
                    |       Compare TDMA, DDMA and TDMA+SCF       |
                    +---------------------------------------------+