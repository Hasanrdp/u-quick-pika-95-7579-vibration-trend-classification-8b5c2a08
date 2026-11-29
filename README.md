[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hasanrdp/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hasanrdp/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classifier

A classifier for irregularly sampled vibration series, for the
[make.fun Vibration Trend Classification and Onset Estimation competition](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
`main.py` reads one case (`timestamps` and `values`, 4 to 30000 readings)
and writes one JSON line, `{"label": ..., "onset_time": ...}`.

## How it works

Everything runs in log10 amplitude space, where a level change is an
additive shift and a multiplicative step is a constant offset.

1. **Floor separation.** Inactive periods log low floor readings (or none
   at all). The floor is the tight low cluster in the sorted values,
   separated from the active readings by the largest multiplicative gap,
   and it is dropped. Everything else is an active reading.
2. **Glitches and restart transients.** A reading far from the median of
   its neighbours is a sensor glitch. A short run of readings right after
   a gap (or an inactive block) that jumps away from the local median and
   comes back is a restart transient. Their *values* are excluded, but
   their *timestamps* still count as active readings, exactly as the
   brief's rules A and B require.
3. **Rules A and B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data` whatever the shape looks like.
4. **Step.** The split whose two segment means differ most significantly
   is found, then refined by least absolute deviation with the levels
   held fixed, which puts the split at the true changepoint instead of
   the most balanced one. The onset is the midpoint between the last
   pre-level reading and the first post-level reading, with a ramp
   back-extrapolation when the transition spans more than 3 days.
5. **Spike.** A multi-reading, multi-day elevation whose tail returns to
   the earlier baseline, and which rises above the pre-existing cycle
   peak (so a cycle crest is never mistaken for a spike).
6. **Sustained rise.** A flat-then-quadratic fit locates the kink; the
   post-kink segment must keep rising (its last third above its middle
   third) beyond the pre-segment's wander. The onset is the kink,
   clamped between the last reading still at baseline and the first
   clearly-elevated reading.
7. **Rule C.** An upward departure only at the very end, with 2 to 5
   elevated readings and under 7 days from its midpoint to the last
   active reading, is `insufficient_data`.
8. **Confirmation.** A change is only labelled when at least 6 active
   readings strictly before onset span at least 10 days and at least 7
   at or after onset span at least 14 days.

## Local verification

Against the kit's 8 public examples, scored with the house checker and
scorer, the entry passes 8 of 8 for 100 points, and two executions write
identical bytes:

```
{"passed": 1, "score": 100, "tests_passed": 8, "tests_total": 8}
```

The entry is deterministic (no randomness, no clock, no network) and
runs in about 60 ms per case on the public examples, and about 0.2 s on
a synthetic 30000-reading case, well inside the 1.2 s cap.

## Layout

- `main.py` — the whole entry (Python 3.13 standard library only).
- `LICENSE` — MIT.
- `.makefun/owner.json` — the payout wallet that claims a prize.
