# E1x summary -- exploratory depth extension (b=2, d=22/24/26)

NOT part of the pre-registered grid (BRIEF section 4 / STAGE1 section 4): run 2026-12-06 after the E1 verdict (rerun 2026-12-08 with the v2 BLAKE2b draw stream), to test whether the E1 crossover between the absolute and scale series (sigma=0.02) completes beyond d=20, as E3's spread-decay rate 0.8075 per ply predicts.  Random-baseline bias measured from E1x's own random rows at each depth; perfect bias is the exact Knuth-Moore closed form.

R_2 = 1.6180, sqrt(2) = 1.4142

| depth | model | sigma | mean exp | se | corr (random bias) | corr (perfect bias) |
|---|---|---|---|---|---|---|
| 22 | absolute | 0.02 | 1.5415 | 0.0018 | 1.4552 | 1.4963 |
| 22 | scale | 0.02 | 1.4600 | 0.0002 | 1.3736 | 1.4147 |
| 22 | random | 0.0 | 1.7044 | 0.0016 | 1.6180 | 1.6591 |
| 24 | absolute | 0.02 | 1.5483 | 0.0014 | 1.4675 | 1.5068 |
| 24 | scale | 0.02 | 1.4560 | 0.0002 | 1.3753 | 1.4146 |
| 24 | random | 0.0 | 1.6988 | 0.0013 | 1.6180 | 1.6573 |
| 26 | absolute | 0.02 | 1.5526 | 0.0011 | 1.4762 | 1.5144 |
| 26 | scale | 0.02 | 1.4529 | 0.0002 | 1.3765 | 1.4147 |
| 26 | random | 0.0 | 1.6944 | 0.0011 | 1.6180 | 1.6562 |

## Combined series (E1 d=8-20 + E1x d=22-26, sigma=0.02, corrected)

| depth | absolute (corr) | scale (corr) | random (corr) | abs - scale (raw) |
|---|---|---|---|---|
| 8 (E1) | 1.3731 | 1.3604 | 1.6180 | +0.0127 |
| 10 (E1) | 1.3745 | 1.3539 | 1.6180 | +0.0205 |
| 12 (E1) | 1.3768 | 1.3553 | 1.6180 | +0.0215 |
| 14 (E1) | 1.3919 | 1.3602 | 1.6180 | +0.0317 |
| 16 (E1) | 1.4055 | 1.3630 | 1.6180 | +0.0424 |
| 18 (E1) | 1.4190 | 1.3639 | 1.6180 | +0.0550 |
| 20 (E1) | 1.4354 | 1.3660 | 1.6180 | +0.0695 |
| 22 (E1x) | 1.4552 | 1.3736 | 1.6180 | +0.0816 |
| 24 (E1x) | 1.4675 | 1.3753 | 1.6180 | +0.0923 |
| 26 (E1x) | 1.4762 | 1.3765 | 1.6180 | +0.0997 |

OLS slope of the corrected series over d=12-26 (8 points, E1 d>=12 + E1x):

- absolute: slope +0.00738 +- 0.00021 per ply; corrected d=12: 1.3768 -> d=26: 1.4762 (R_2 = 1.6180)
- scale: slope +0.00153 +- 0.00013 per ply; corrected d=12: 1.3553 -> d=26: 1.3765 (sqrt(2) = 1.4142)
- separation at d=22: abs - scale = +0.0816 vs 3*combined s.e. = 0.0055 OK
- separation at d=24: abs - scale = +0.0923 vs 3*combined s.e. = 0.0044 OK
- separation at d=26: abs - scale = +0.0997 vs 3*combined s.e. = 0.0032 OK
- Richardson (1/d) on d=24,26, absolute sigma=0.02: 1.6049 (s.e. 0.0221)
- Richardson (1/d) on d=24,26, scale sigma=0.02: 1.4160 (s.e. 0.0032)
- Richardson (1/d) on d=24,26, random sigma=0.0: 1.6424 (s.e. 0.0210)
