[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/indraHA01/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/indraHA01/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Built for the [make.fun bounty](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): read an irregularly sampled vibration series and report its trend (`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`) plus the onset time of any change. Python 3.13, standard library only, one file (`main.py`, ~6 KB).

## The angle: end-anchored regime-shape classification in log space

Most change-point detectors ask "where did the level shift?" and get fooled by everything this brief throws at them — inactive floor readings, restart transients, recurring operating levels, weekly cycles, heavy-tailed noise, gaps of weeks. This entry instead asks "what shape is the whole series?" and works backwards from the end:

- **Floor first.** Inactive periods log near-zero floor readings. A 2-means split on the log values below the overall median separates the tight floor cluster from live readings, scale-free — no hard-coded amplitude.
- **Glitches dropped, rules A/B/C applied exactly.** Isolated spikes far from both neighbours are removed; fewer than 15 active readings or an active span under 14 days is `insufficient_data`; a departure confined to the last 2–5 readings, under 7 days from its midpoint, is `insufficient_data` too — unless it is a return to an earlier high regime.
- **Spike before step.** A middle hump is tested before any step/rise logic, comparing the peak window against the level *after* the peak (the recovery segment), so a steep rise is never mistaken for a spike — the comparison that broke naive peak-vs-end tests on dense series.
- **Step vs rise by post-onset slope.** The onset is the midpoint of the two readings bracketing the change (where the reference onsets sit); a step's onset is refined by the best two-constant split, a rise's by the first confirmed crossing above baseline that keeps climbing within 10 days.

## Check locally

```sh
mkdir -p out
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3 main.py
```

Against the kit's 8 public examples it passes **8/8** with the house checker (`examples/reference/checker/main.ts`), and a 30,000-reading series classifies in ~0.14 s (cap 1.2 s).

## Files

- `main.py` — the whole entry: reads one JSON line per `.in` file from `MAKEFUN_INPUT_DIR`, writes `{"label", "onset_time"}` per `.out` file to `MAKEFUN_OUTPUT_DIR`.
- `LICENSE` — MIT.
