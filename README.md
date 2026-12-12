# AoI in FD cooperative mixed VLC/RF NOMA networks

MATLAB code for the paper "AoI Analysis in Full-Duplex Cooperative Mixed VLC/RF NOMA Networks" (S. Masombo, M. Elsabrouty). Run `fd_co_noma_aoi` in MATLAB, or in GNU Octave with the statistics package. The script writes Figures A to F as PNG files in the current folder.

## Changes in this revision

This revision applies the corrections of the review of December 12, 2026.

1. **Geometry.** The LED is at height `H` and each user at a horizontal distance `r_i`. The irradiance and incidence angles are computed from the positions, and a user outside the field of view receives no VLC signal. UE2 is placed near the edge of the field of view.
2. **RF link budget.** Every RF link includes the free-space reference loss at `d0 = 1` m and `fc = 2.4` GHz. The RF noise follows from the bandwidth and the noise figure (-91 dBm). With `Prel = -20` dBm, the mean SNR of the relay link is 29.7 dB.
3. **Line-of-sight blockage.** The AP-UE2 VLC link is blocked with probability `pb` in each slot. The relay-only BLER (31) now enters the BLER of UE2.
4. **Exact BLER of UE1.** Both SIC stages are averaged jointly over the same channel, so the product approximation (14) is no longer used.
5. **Fair baselines.** `Prel` is added to the AP power of plain NOMA. The RF-only baseline is compared at equal mean SNR of the AP-UE1 link, and its self-interference suppression is a parameter (`SIsupp_dB`).
6. **Power range and plots.** The power is limited to 40 dBm, simulated BLER is plotted only above 1e-5, and the figures have a white background and no titles.

## Figures

| File | Content |
|------|---------|
| `figA_bler_validation.png` | Average BLER of UE1 and UE2 versus P, analysis and simulation, three turbulence regimes |
| `figB_ewsaoi_vs_pb.png` | EWSAoI versus blockage probability at P = 15 dBm, five schemes |
| `figC_ewsaoi_vs_P.png` | EWSAoI versus P at pb = 0.3, five schemes |
| `figD_ewsaoi_vs_alpha1.png` | EWSAoI versus alpha_1 of the proposed scheme at 5, 10 and 15 dBm |
| `figE_ewsaoi_vs_SI.png` | EWSAoI of the proposed and RF-only schemes versus self-interference suppression |
| `figF_ewsaoi_vs_Prel.png` | EWSAoI of the proposed scheme versus relay power |

## Results of a test run

These values come from a run in GNU Octave 8.4 with 2x10^5 Monte Carlo slots (the default is 10^6), weak turbulence:

- The EWSAoI from the analysis and from the simulation differ by at most 0.22% (Fig. C).
- At pb = 0.3, plain NOMA has a lower EWSAoI than the proposed scheme from P = 18 dBm on (Fig. C).
- At P = 15 dBm, the EWSAoI of plain NOMA rises from 1.31 at pb = 0 to 2.12 at pb = 0.5 and 8.60 at pb = 0.9, while the proposed scheme stays at 1.50 (Fig. B).
- The best power allocation is alpha_1 = 0.30 at 5, 10 and 15 dBm (Fig. D).
- With 30 dB of self-interference suppression, the RF-only scheme reaches an EWSAoI of 66.0; it matches the proposed scheme only at about 110 dB (Fig. E).

Because the AoI of UE2 resets to 2 after every success, the EWSAoI of the proposed scheme cannot fall below 1.5. The gain over plain NOMA therefore appears at low power or under frequent blockage.

## Notes

- The moderate and strong turbulence regimes are a stress test. Over a few metres, visible-light turbulence is weak.
- The VLC-only baseline neglects optical self-interference at UE1.
- The test run did not produce the PNG files, since the test machine had no graphics output; the figure code has not been checked by eye.
