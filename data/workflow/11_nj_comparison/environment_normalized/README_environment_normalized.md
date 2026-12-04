# PETM Cross-Environment Normalized Comparison

This folder contains first-pass comparison figures for four PETM records across depositional environments:

- Qimugen P1: marginal marine
- Howards Tract: shallow shelf
- Bighorn Basin BBCP: terrestrial
- DSDP Site 401: bathyal deep sea

The comparison is anchored by local CIE-expression phase:

```text
onset = 0
recovery = 1
```

Proxy values are shown as within-record robust z-scores over the onset-to-recovery window. This makes the plots useful for comparing event structure, not absolute proxy amplitudes.

Important: setting each local onset to 0 and each local recovery to 1 does not assume that PETM/CIE duration was identical across environments. It only rescales each record to its own local expression of the event. Use this figure for phase/order/regime comparison, not duration comparison.

## Recommended Figure

Use this as the current best paleoclimate-style candidate:

- `fig_environment_four_record_vertical_tracks_pub.png`
- `fig_environment_four_record_vertical_tracks_pub.pdf`

This version uses a vertical event axis and separates each proxy into its own narrow track, which is closer to common stratigraphic/paleoclimate figure style.

## Backup Figures

- `fig_environment_four_record_vertical_tracks.png`: same proxy-track concept but with a larger title.
- `fig_environment_four_record_normalized_vertical.png`: four site panels, proxies overlaid within each site.
- `fig_environment_four_record_normalized.png`: horizontal event-axis quicklook.
- `fig_environment_track_availability_matrix.png/pdf`: per-site proxy availability and point-count matrix.
- `fig_environment_depth_domain_anchor_qc.png/pdf`: raw depth/MCD-domain check of anchor positions before event normalization.
- `fig_environment_vertical_*.png/pdf`: single-site vertical panels.
- `fig_environment_normalized_*.png/pdf`: single-site horizontal panels.

## Data Products

- `environment_four_record_normalized_proxy_long.csv`: all plotted proxy points.
- `environment_four_record_event_anchors.csv`: onset, peak, and recovery anchors.
- `environment_four_record_anchor_diagnostics.csv`: local onset-recovery thickness, onset-peak and peak-recovery spans, peak phase, and anchor notes.
- `environment_four_record_vertical_track_manifest.csv`: per-track source IDs, point counts, event coverage, z-score range, and anchor confidence.
- `figure_caption_environment_vertical_tracks.md`: bilingual figure-caption draft.
- `environment_four_record_normalized_notes.md`: short method/caveat note.

## Current Anchor Status

- Qimugen P1: working anchor from Paper 1 carbonate δ13C stage table.
- Howards Tract: first-pass anchor picked from downloaded bulk δ13C.
- Bighorn Basin BBCP: provisional sparse anchor from n-alkane δ13C.
- DSDP Site 401: provisional anchor from foraminiferal δ13C and carbonate/XRF recovery behavior.

## Scientific Caveats

- This is CIE/event-anchored comparison, not wiggle matching.
- The vertical coordinate is local CIE phase, not absolute age, not absolute depth, and not a claim of equal CIE duration.
- Different environments may record different apparent CIE durations because of sedimentation rate, hiatus/condensation, facies sensitivity, carbon-pool residence time, carbonate dissolution, terrestrial soil residence time, and proxy-specific smoothing.
- Robust z-score normalizes away absolute geochemical amplitude.
- Howards Tract XRF Ca and magnetic susceptibility are used as available high-resolution shelf proxies.
- Site 401 XRF log-ratios are useful screening proxies but contain large spikes; interpret trends rather than individual excursions.
- Bighorn Basin BBCP is sparse, so its event structure should be treated as qualitative until final anchors are checked against the source stratigraphy.

## Rebuild Command

Run from the project root:

```bash
python scripts/plot_environment_four_record_normalized.py
```

The script rewrites the figures, proxy-long table, anchor table, track manifest, and notes in this folder.

## Verification

Run:

```bash
python -m unittest tests/test_nj_comparison.py tests/test_environment_comparison.py
python -m compileall paper1_workflow scripts
```

The environment tests check that onset is deeper than recovery for all four records, normalized anchors remain in the expected order, and plotted tracks retain non-empty source IDs.
