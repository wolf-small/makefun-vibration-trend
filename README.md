# Vibration Trend Classification and Onset Estimation

[![make.fun competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/wolf-small/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/wolf-small/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08). `main.py` (Python 3.13, standard library only) reads `timestamps`/`values` JSON from each `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes `{"label": ..., "onset_time": ...}` to the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`): log-space robust levels, inactive-floor separation, piecewise least-squares change points, onset by transition/baseline intersection.

Run: `python3 main.py`
