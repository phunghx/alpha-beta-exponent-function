## E4d (rerun with the v2 draw stream): the frontier at larger depth

Same grid as E4 (b=2, eps x p, 64 trees per cell) at depths 20 and 24.  Per cell: mean and standard error of the per-tree exponent N_d^(1/d).

### depth 20

| eps \ p | p=0.0 | p=0.25 | p=0.5 | p=0.75 | p=1.0 |
|---|---|---|---|---|---|
| 0.0 | 1.4640 | 1.6110 | 1.7165 | 1.8186 | 1.9187 |
| 0.1 | 1.4991 | 1.6182 | 1.7173 | 1.8074 | 1.8996 |
| 0.25 | 1.5429 | 1.6357 | 1.7120 | 1.7935 | 1.8689 |
| 0.5 | 1.6071 | 1.6588 | 1.7159 | 1.7634 | 1.8151 |
| 0.75 | 1.6645 | 1.6881 | 1.7122 | 1.7389 | 1.7633 |
| 1.0 | 1.7152 | 1.7169 | 1.7120 | 1.7146 | 1.7136 |

P3 check (monotone non-decreasing in eps, per fixed p):
- p=0.0: MONOTONE non-decreasing
  - interior min at eps=0.1 (1.4991); vs eps=0 (1.4640): -0.0350 (-23.8 se); vs eps=1 (1.7152): +0.2161 (89.5 se): no dip (monotone-side)
- p=0.25: MONOTONE non-decreasing
  - interior min at eps=0.1 (1.6182); vs eps=0 (1.6110): -0.0072 (-2.3 se); vs eps=1 (1.7169): +0.0987 (31.8 se): no dip (monotone-side)
- p=0.5: MONOTONE non-decreasing
  - interior min at eps=0.25 (1.7120); vs eps=0 (1.7165): +0.0045 (1.5 se); vs eps=1 (1.7120): -0.0001 (-0.0 se): no dip (monotone-side)
- p=0.75: DECREASES (P3 violated) (drops 0.0->0.1: -0.0112, 0.1->0.25: -0.0139, 0.25->0.5: -0.0302, 0.5->0.75: -0.0244, 0.75->1.0: -0.0244, each beyond 2 combined se)
  - interior min at eps=0.75 (1.7389); vs eps=0 (1.8186): +0.0797 (33.2 se); vs eps=1 (1.7146): -0.0244 (-8.7 se): no dip (monotone-side)
- p=1.0: DECREASES (P3 violated) (drops 0.0->0.1: -0.0192, 0.1->0.25: -0.0307, 0.25->0.5: -0.0537, 0.5->0.75: -0.0519, 0.75->1.0: -0.0497, each beyond 2 combined se)
  - interior min at eps=0.75 (1.7633); vs eps=0 (1.9187): +0.1555 (71.4 se); vs eps=1 (1.7136): -0.0497 (-16.2 se): no dip (monotone-side)

Reproduction-averaging (naive) prediction, p=0.5 (R_perfect=1.4640, R_worst=1.9187, R_random=1.7144 at depth 20):
| eps | measured | naive | measured - naive |
|---|---|---|---|
| 0.0 | 1.7165 | 1.6760 | +0.0405 |
| 0.1 | 1.7173 | 1.6798 | +0.0374 |
| 0.25 | 1.7120 | 1.6856 | +0.0265 |
| 0.5 | 1.7159 | 1.6951 | +0.0208 |
| 0.75 | 1.7122 | 1.7048 | +0.0074 |
| 1.0 | 1.7120 | 1.7144 | -0.0025 |

- P1: R(0,0) = 1.4640 (sqrt(2) = 1.4142; finite-depth offset +0.0498)
- P2: R(1,p) = 1.7152, 1.7169, 1.7120, 1.7146, 1.7136; random baseline at depth 20 is 1.7164 +- 0.0018 (100 trees); max deviation 0.0044

### depth 24

| eps \ p | p=0.0 | p=0.25 | p=0.5 | p=0.75 | p=1.0 |
|---|---|---|---|---|---|
| 0.0 | 1.4556 | 1.5944 | 1.6996 | 1.8051 | 1.9079 |
| 0.1 | 1.4896 | 1.6043 | 1.6985 | 1.7926 | 1.8863 |
| 0.25 | 1.5349 | 1.6212 | 1.7004 | 1.7792 | 1.8581 |
| 0.5 | 1.5925 | 1.6496 | 1.7009 | 1.7516 | 1.8040 |
| 0.75 | 1.6492 | 1.6760 | 1.7029 | 1.7268 | 1.7521 |
| 1.0 | 1.7020 | 1.6953 | 1.6986 | 1.7000 | 1.6988 |

P3 check (monotone non-decreasing in eps, per fixed p):
- p=0.0: MONOTONE non-decreasing
  - interior min at eps=0.1 (1.4896); vs eps=0 (1.4556): -0.0339 (-28.1 se); vs eps=1 (1.7020): +0.2125 (109.5 se): no dip (monotone-side)
- p=0.25: MONOTONE non-decreasing
  - interior min at eps=0.1 (1.6043); vs eps=0 (1.5944): -0.0099 (-3.9 se); vs eps=1 (1.6953): +0.0910 (34.6 se): no dip (monotone-side)
- p=0.5: MONOTONE non-decreasing
  - interior min at eps=0.1 (1.6985); vs eps=0 (1.6996): +0.0011 (0.5 se); vs eps=1 (1.6986): +0.0001 (0.1 se): no dip (monotone-side)
- p=0.75: DECREASES (P3 violated) (drops 0.0->0.1: -0.0125, 0.1->0.25: -0.0134, 0.25->0.5: -0.0276, 0.5->0.75: -0.0247, 0.75->1.0: -0.0269, each beyond 2 combined se)
  - interior min at eps=0.75 (1.7268); vs eps=0 (1.8051): +0.0783 (38.6 se); vs eps=1 (1.7000): -0.0269 (-11.7 se): no dip (monotone-side)
- p=1.0: DECREASES (P3 violated) (drops 0.0->0.1: -0.0216, 0.1->0.25: -0.0282, 0.25->0.5: -0.0541, 0.5->0.75: -0.0518, 0.75->1.0: -0.0534, each beyond 2 combined se)
  - interior min at eps=0.75 (1.7521); vs eps=0 (1.9079): +0.1557 (94.2 se); vs eps=1 (1.6988): -0.0534 (-23.8 se): no dip (monotone-side)

Reproduction-averaging (naive) prediction, p=0.5 (R_perfect=1.4556, R_worst=1.9079, R_random=1.6989 at depth 24):
| eps | measured | naive | measured - naive |
|---|---|---|---|
| 0.0 | 1.6996 | 1.6665 | +0.0331 |
| 0.1 | 1.6985 | 1.6697 | +0.0288 |
| 0.25 | 1.7004 | 1.6745 | +0.0259 |
| 0.5 | 1.7009 | 1.6826 | +0.0183 |
| 0.75 | 1.7029 | 1.6908 | +0.0121 |
| 1.0 | 1.6986 | 1.6989 | -0.0003 |

- P1: R(0,0) = 1.4556 (sqrt(2) = 1.4142; finite-depth offset +0.0414)
- P2: R(1,p) = 1.7020, 1.6953, 1.6986, 1.7000, 1.6988; random baseline at depth 24 is 1.6988 +- 0.0013 (100 trees); max deviation 0.0034

