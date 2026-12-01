# Vibration Trend Classification and Onset Estimation

[![make.fun bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/TUHIN729/vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/TUHIN729/vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify a vibration-amplitude series and estimate when its baseline first
departed: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or
`insufficient_data` (rules A/B/C from the bounty brief). The onset is the
midpoint between the active readings bracketing the departure, so it lands
correctly inside sampling gaps.

## How it works

Everything runs on log10 amplitudes, turning multiplicative level changes
into additive shifts and taming heavy-tailed noise.

- **Floor/active split.** Inactive periods log a low, tight floor cluster.
  A step's two levels are never mistaken for floor/active: a clean time
  split only counts as floor when the upper group is a short burst
  (under 14 days, the rule-B shape) or the lower group sits at
  sensor-floor scale.
- **Glitch rejection.** Isolated readings far from a local median, with
  stable neighbours on both sides, are dropped; they still count as active
  timestamps for the confirmation rules.
- **Spike detection.** A multi-reading, multi-day run well above the early
  baseline that later recovers toward it.
- **Onset.** A sustained-jump detector (a step above the recent 90th
  percentile, with no return below it for 20 days), backed by a
  level-crossing detector anchored on a two-line least-squares scan, with a
  short walk-back to the edge of the pre-change band so slow rises get an
  onset near the true departure. Each candidate must pass the brief's
  confirmation rules (at least 6 pre-onset readings spanning 10 days, at
  least 7 post-onset spanning 14 days) and a significance test.
- **Classification.** A spike when the end returns to baseline after a
  peak; a sustained rise when the post-onset slope keeps climbing;
  otherwise a persistent step.
- **Rule C.** A clear upward departure only at the very end (2–5 elevated
  readings, under 7 days from the departure midpoint to the last active
  reading) is insufficient data, not a change.

Deterministic, Python 3.13 standard library only, O(n log n) — a
30,000-point series classifies in well under a second.

## How to run locally

```sh
mkdir -p /tmp/vib-in /tmp/vib-out
cp <kit>/examples/input/dev-*.in /tmp/vib-in/
MAKEFUN_INPUT_DIR=/tmp/vib-in MAKEFUN_OUTPUT_DIR=/tmp/vib-out python3 main.py
cat /tmp/vib-out/dev-1.out
# {"label": "sustained_rise", "onset_time": 42.0869}
```

`main.py` reads every `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`)
and writes the matching `.out` file to `MAKEFUN_OUTPUT_DIR` (default
`/output`). Each output is one JSON line: `{"label": ..., "onset_time": ...}`
with `onset_time` null for `no_change` and `insufficient_data`.

## Results

All 8 public dev examples pass (label exact, onset within the 4-day
tolerance): dev-1 sustained_rise 42.0869 (exact), dev-2 no_change, dev-3
insufficient_data, dev-4 step_stable 74.088 (exact), dev-5 no_change,
dev-6 step_stable 49.2 (ref 50.9925), dev-7 spike_recovery 38.7081 (ref
38.9931), dev-8 no_change. 12/12 hand-built edge cases (rules A, B, C,
spike, slow rise, step across a gap, restart transient, drift, tail step)
also pass. Repeated runs produce byte-identical outputs.
