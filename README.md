[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oponopon31/vibration-trend-classifier/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oponopon31/vibration-trend-classifier/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration trend classification and onset estimation

A single-file Python 3.13 (standard library only) classifier for the
make.fun bounty "Vibration Trend Classification and Onset Estimation".
It reads an irregularly sampled vibration series and reports its
underlying trend (`sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, `insufficient_data`) plus the onset time of any change.

## How it works

All statistics are robust and the run is deterministic (no randomness,
no wall clock), so two executions write identical bytes.

1. **Log space + floor detection.** Values are log-transformed. Low
   "floor" readings logged during inactive periods are detected
   iteratively: a large gap below the operating level, with floor
   readings interleaved through (or surrounding) the operating
   readings. A second pass catches the majority-floor case — a short
   operating window surrounded in time by floor readings with no
   floor readings inside the window — while a spike's baseline
   readings keep coming interleaved through its window, so a spike
   is never mistaken for floor.
2. **Glitch removal.** Isolated single-reading spikes/dips are
   dropped when both neighbours agree and the reading is far from
   them.
3. **Time-binned robust medians.** Surviving readings are binned in
   time; each bin contributes its median time and median level.
4. **Model comparison.** Four models are fit on the bin levels with
   prefix-sum SSE: flat, step (two means), kink (two line segments =
   sustained rise), spike (three means with recovery). A model wins
   only when it clearly beats flat (and step, where relevant) under
   robust-sigma gates.
5. **Rules A/B/C.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data` regardless of shape; so is
   a clear upward departure only at the very end with 2–5 elevated
   readings inside 7 days (rule C). Glitches count toward the active
   readings, per the brief.
6. **Onset.** Step/spike onsets are refined from the bin boundary to
   the midpoint of the bracketing active readings. Rise onsets are
   the median of three estimators: hockey-stick fits in log and
   original scale, plus the kink join.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads every `.in` file in the input directory (one JSON
line with `timestamps` and `values`) and writes the matching `.out`
file with exactly `{"label": ..., "onset_time": ...}`.

## Verification

Against the 8 public dev examples, checked with the kit's own
reference checker: **8/8 pass** (labels and onsets within tolerance),
~0.06 s per case (cap 1.2 s). A synthetic stress suite built to
mimic the observed patterns (floor runs, glitches, cycles, gaps,
transients, dense end-burst) scores 94/125, weakest on slow-rise
onsets and small steps/spikes near the detection gates.
