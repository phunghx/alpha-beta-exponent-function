## E5: spread decay under branch-dependent values

Newborn-type value model: each (level, branch) pair carries a shared offset (60% of the iid U[0,1] leaf variance in total), plus iid leaf noise (40%); values clipped to [0,1].  Depths as in E3 (b=2: d=16, b=3: d=14, b=4: d=12), 32 trees per b.  Per level: std of the node values, pooled over trees.

### b = 2 (d = 16)

| height | mean std | se |
|---|---|---|
| 0 | 0.2293 | 0.0021 |
| 1 | 0.2062 | 0.0031 |
| 2 | 0.1960 | 0.0028 |
| 3 | 0.1764 | 0.0036 |
| 4 | 0.1673 | 0.0034 |
| 5 | 0.1524 | 0.0035 |
| 6 | 0.1424 | 0.0035 |
| 7 | 0.1315 | 0.0036 |
| 8 | 0.1209 | 0.0039 |
| 9 | 0.1098 | 0.0036 |
| 10 | 0.1012 | 0.0036 |
| 11 | 0.0943 | 0.0042 |
| 12 | 0.0820 | 0.0044 |
| 13 | 0.0660 | 0.0044 |
| 14 | 0.0535 | 0.0038 |
| 15 | 0.0345 | 0.0043 |

log-linear fit over h = 1..15: rate = 0.8972 per ply, 95% c.i. [0.8817, 0.9129] (slope -0.1085 +- 0.0089, R^2 = 0.9199)
E3 (iid) rate 0.8075; AKDN-theory rate 0.8090.  Deviation from E3: +11.1%
**E5 verdict b=2: MET** (geometric decay: c.i. inside (0, 1))

### b = 3 (d = 14)

| height | mean std | se |
|---|---|---|
| 0 | 0.2390 | 0.0028 |
| 1 | 0.2024 | 0.0031 |
| 2 | 0.1957 | 0.0026 |
| 3 | 0.1718 | 0.0031 |
| 4 | 0.1628 | 0.0031 |
| 5 | 0.1493 | 0.0035 |
| 6 | 0.1413 | 0.0036 |
| 7 | 0.1322 | 0.0038 |
| 8 | 0.1222 | 0.0039 |
| 9 | 0.1116 | 0.0038 |
| 10 | 0.1013 | 0.0037 |
| 11 | 0.0876 | 0.0036 |
| 12 | 0.0677 | 0.0034 |
| 13 | 0.0362 | 0.0034 |

log-linear fit over h = 1..13: rate = 0.8935 per ply, 95% c.i. [0.8689, 0.9189] (slope -0.1126 +- 0.0143, R^2 = 0.8493)
E3 (iid) rate 0.7122; AKDN-theory rate 0.7160.  Deviation from E3: +25.5%
**E5 verdict b=3: MET** (geometric decay: c.i. inside (0, 1))

### b = 4 (d = 12)

| height | mean std | se |
|---|---|---|
| 0 | 0.2471 | 0.0020 |
| 1 | 0.1931 | 0.0033 |
| 2 | 0.1926 | 0.0026 |
| 3 | 0.1644 | 0.0034 |
| 4 | 0.1582 | 0.0032 |
| 5 | 0.1434 | 0.0029 |
| 6 | 0.1366 | 0.0027 |
| 7 | 0.1217 | 0.0024 |
| 8 | 0.1093 | 0.0028 |
| 9 | 0.0942 | 0.0026 |
| 10 | 0.0773 | 0.0028 |
| 11 | 0.0579 | 0.0031 |

log-linear fit over h = 1..11: rate = 0.8946 per ply, 95% c.i. [0.8780, 0.9116] (slope -0.1113 +- 0.0096, R^2 = 0.9377)
E3 (iid) rate 0.6618; AKDN-theory rate 0.6574.  Deviation from E3: +35.2%
**E5 verdict b=4: MET** (geometric decay: c.i. inside (0, 1))

