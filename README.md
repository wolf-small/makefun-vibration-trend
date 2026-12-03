# Vibration Trend Classification and Onset Estimation

[![make.fun competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/wolf-small/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/wolf-small/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

`main.py` (Python 3.13, standard library only) reads a JSON line with
`timestamps` and `values` from each `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes `{"label": ..., "onset_time": ...}` to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Approach: log-space robust level estimation with inactive/floor reading
separation, insufficient-data rules on active readings, change-point
detection by piecewise least-squares fits, classification by end-vs-peak
geometry and post-onset slope, and onset refinement by intersecting the
fitted transition with the baseline level.

## Run

```sh
python3 main.py
```
