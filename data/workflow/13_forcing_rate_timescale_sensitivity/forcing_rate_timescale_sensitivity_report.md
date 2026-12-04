# Forcing-rate vs intrinsic-timescale sensitivity

## Inputs and definitions

- Proxy window for intrinsic timescale: 75.5-90.0 m.
- Proxy sampling grid used for AR(1): 0.05 m.
- Primary intrinsic estimate: AR(1) e-folding length after linear detrending within the reference window.
- Primary proxy variant: unsmoothed standardized 5 cm proxy series; smoothed proxy series are included as a sensitivity check.
- Secondary check: first ACF lag below 1/e, also on linearly detrended residuals.
- The paired-rate table uses the same sedimentation-rate scenario for forcing and intrinsic lengths; therefore that ratio is controlled by depth-domain lengths.
- A separate two-rate grid allows the event/forcing interval and pre-CIE reference window to have different sedimentation rates.

## Main numerical result

- Full observed CIE descent: forcing interval 5.14 m, magnitude 2.44 permil, median ratio 0.03 (IQR 0.02-0.03), event/reference sed-rate multiplier for ratio=1: 33.1x.
- Terminal onset-to-nadir descent: forcing interval 0.85 m, magnitude 1.28 permil, median ratio 0.18 (IQR 0.15-0.19), event/reference sed-rate multiplier for ratio=1: 5.5x.
- Smoothed full observed CIE descent: forcing interval 5.14 m, magnitude 2.44 permil, median ratio 0.13 (IQR 0.12-0.15), event/reference sed-rate multiplier for ratio=1: 7.5x.
- Smoothed terminal onset-to-nadir descent: forcing interval 0.85 m, magnitude 1.28 permil, median ratio 0.81 (IQR 0.73-0.90), event/reference sed-rate multiplier for ratio=1: 1.2x.

## Interpretation boundary

- Ratios >=1 mean the estimated intrinsic adjustment time is longer than, or comparable to, the forcing time.
- The full observed CIE descent is the conservative test because it uses the longer forcing interval.
- The terminal onset-to-nadir definition is a rapid-forcing end-member and should not be treated as the only PETM forcing duration.
- This analysis is a plausibility and sensitivity test for rate-induced behavior; it is not a strict critical-rate proof.

## Output files

- forcing_definitions.csv
- intrinsic_proxy_timescales.csv
- acf_by_proxy.csv
- timescale_ratio_sensitivity.csv
- timescale_ratio_proxy_level.csv
- intrinsic_timescale_by_sedimentation_rate.csv
- timescale_ratio_2d_sedimentation_grid.csv
- timescale_ratio_sensitivity.png
