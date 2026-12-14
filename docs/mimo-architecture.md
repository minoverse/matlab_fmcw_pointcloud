# FMCW MIMO RADAR | SYSTEM ARCHITECTURE (TDMA / DDMA / DDMA+SCF)

```text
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
| TDMA                    |   | DDMA                    |   | DDMA+SCF                |
|                         |   |                         |   |                         |
| Split TX time slots     |   | Doppler FFT             |   | Step-aware Doppler FFT  |
| Doppler FFT per TX      |   | Separate coded bands    |   | Separate coded bands    |
|                         |   | Align Doppler bins      |   | Align Doppler bins      |
|                         |   |                         |   | Align step/motion phase |
|                         |   |                         |   | Synthesize fine range   |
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
                    |       Compare TDMA, DDMA and DDMA+SCF       |
                    +---------------------------------------------+
```