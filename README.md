# Vibration Trend Classification

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hasanrdp/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hasanrdp/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies the vibration trend of an irregularly sampled series and estimates
the onset of any change. One JSON line in, one JSON line out.

## Input / output

Each `.in` file is one JSON line:

```json
{"timestamps": [0.0, 1.2, 2.5, ...], "values": [1.02, 0.98, 1.05, ...]}
```

Each `.out` file is one JSON line:

```json
{"label": "step_stable", "onset_time": 74.1505}
```

`onset_time` is a number only for `sustained_rise`, `step_stable` and
`spike_recovery`; it is `null` for `no_change` and `insufficient_data`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## How it works

Everything runs in log space, on the Python standard library only. The
classifier is deterministic: same input, same output, every time.

1. **Inactive floor readings are split off.** The sensor logs a tight low
   cluster (near zero) while it is off. Floor readings are found two ways:
   the largest multiplicative gap (at least 2x) in the low end of the value
   distribution, and low runs (4+ consecutive readings at or below 0.2)
   whose level sits far below the readings around them.
2. **Insufficient-data rules, on active readings.** Fewer than 15 active
   readings, or an active span under 14 days, is `insufficient_data`.
3. **Isolated glitches are dropped.** A reading far from the medians on
   both sides of it (over 2.5x above or under 0.4x below) is a lone glitch,
   not a change. A genuine step agrees with one side, so it survives.
4. **Departure scan.** The baseline level and drift come from the first
   quarter of the series only, so a change later on can never drag the
   baseline up. The first sustained exceedance of the baseline on a
   7-reading rolling median is the departure; brief restart transients
   are skipped and the scan continues. An early noise burst with no
   confirmed baseline before it is skipped the same way.
5. **Onset refinement.** The onset is pinned by walking back on a
   3-reading rolling median to the last reading still consistent with
   the baseline. A continuing rise gets one more refinement: the early
   climb is extrapolated back to the baseline level in value space.
6. **Shape.** A change is confirmed only with at least 6 active readings
   before the onset spanning 10 days and at least 7 after spanning 14
   days. Then the post-onset shape decides: a multi-day elevation that
   comes most of the way back is a `spike_recovery`; a level that keeps
   climbing is a `sustained_rise`; a level that jumps and stays is a
   `step_stable`; anything else is `no_change`.

## Running it

```sh
python3 main.py
```

Reads every `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes
the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). A
single pair can also be given directly:

```sh
python3 main.py input.in output.out
```

## Validation

Local, against the kit's 8 dev cases with the official checker and the
house scorer:

- kit checker: **8/8 PASS**
- house scorer: **100/100** (8/8 cases, 100 points)
- deterministic: two runs produce byte-identical outputs; all 8 cases
  run in ~0.05 s total

Per-case results (predicted onset vs reference):

| case | label | onset (predicted / reference) |
| ---- | ----- | ----------------------------- |
| dev-1 | sustained_rise | 40.4666 / 42.0869 |
| dev-2 | no_change | — |
| dev-3 | insufficient_data | — |
| dev-4 | step_stable | 74.1505 / 74.088 |
| dev-5 | no_change | — |
| dev-6 | step_stable | 50.7 / 50.9925 |
| dev-7 | spike_recovery | 38.0 / 38.9931 |
| dev-8 | no_change | — |

All predicted onsets sit within the checker's tolerance of the reference
onset (inside the bracketing readings).
