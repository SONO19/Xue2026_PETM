# Candidate Proxy Full-Depth Behavior Screen

## Method

- Depth range screened: 0-125 m
- 5 cm binned values; robust z-scores; 0.25 m rolling median smoothing
- Jump metric at center z: median(z+0.5 to z+1.5 m) minus median(z-1.5 to z-0.5 m)
- CIE score is the percentile rank of the 72 m jump among all full-depth centers for the same proxy.

## Strong Event/Regime Proxies

- Ti_Ca: CIE percentile 99.8; CIE jump 1.63; top5 PETM events 1; top5 other-depth events 4
- Ca_Fe: CIE percentile 99.8; CIE jump -1.45; top5 PETM events 1; top5 other-depth events 4
- K_Ca: CIE percentile 99.3; CIE jump 1.37; top5 PETM events 1; top5 other-depth events 4
- Rb_Sr: CIE percentile 98.8; CIE jump 1.14; top5 PETM events 1; top5 other-depth events 4
- Ca_Sr: CIE percentile 98.6; CIE jump -1.44; top5 PETM events 1; top5 other-depth events 4
- PC1: CIE percentile 97.9; CIE jump 0.87; top5 PETM events 0; top5 other-depth events 4
- MS_scan_z: CIE percentile 72.3; CIE jump 0.64; top5 PETM events 0; top5 other-depth events 5

## Lithology / Sorting Context Proxies

- K_Ti: CIE percentile 98.2; CIE jump -2.13; top5 PETM events 1; top5 other-depth events 2
- Si_Ti: CIE percentile 96.2; CIE jump -1.10; top5 PETM events 0; top5 other-depth events 4
- Zr_Ti: CIE percentile 86.6; CIE jump -0.86; top5 PETM events 0; top5 other-depth events 4
- Al_Si: CIE percentile 29.8; CIE jump 0.22; top5 PETM events 0; top5 other-depth events 3
- Zr_Rb: CIE percentile 29.3; CIE jump -0.14; top5 PETM events 0; top5 other-depth events 4

## Diagnostic / SI Proxies

- Mn_Fe: CIE percentile 99.8; CIE jump -1.80; top5 PETM events 1; top5 other-depth events 3
- Ba_Sr: CIE percentile 97.1; CIE jump 1.07; top5 PETM events 0; top5 other-depth events 3
- V_Cr: CIE percentile 91.8; CIE jump 1.30; top5 PETM events 0; top5 other-depth events 4

## Output Tables

- `candidate_proxy_full_depth_screen_summary.csv`
- `candidate_proxy_CIE_jump_full_depth_rank.csv`
- `candidate_proxy_top_full_depth_events.csv`
- `candidate_proxy_full_depth_sliding_jumps.csv`

