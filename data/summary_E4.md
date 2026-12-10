# E4 summary -- Theorem 3 (safeguarded ordering advice)

Rerun 2026-12-08 with the v2 BLAKE2b draw stream (ordering.py); the v1 crc32 results are archived in data/archive_crc32_v1/ and are invalid for the stated model.

Design: b=2, depth 16; safeguarded scheme mixing advice with random order at rate eps, advice corrupted (worst order) with probability p; 64 trees per point. Predicted curve (stated in ordering.py before the run): P1 consistency R(0,0)=sqrt(b); P2 nullification R(1,p)=R_b for all p; P3 monotone non-decreasing in eps; P4 robustness bound R(eps,p) <= (1-eps)R(0,p) + eps*R_b.

| eps | p | mean exp | se |
|---|---|---|---|
| 0.0 | 0.0 | 1.4766 | 0.0000 |
| 0.0 | 0.25 | 1.6272 | 0.0026 |
| 0.0 | 0.5 | 1.7329 | 0.0025 |
| 0.0 | 0.75 | 1.8338 | 0.0019 |
| 0.0 | 1.0 | 1.9305 | 0.0009 |
| 0.1 | 0.0 | 1.5131 | 0.0021 |
| 0.1 | 0.25 | 1.6329 | 0.0029 |
| 0.1 | 0.5 | 1.7344 | 0.0025 |
| 0.1 | 0.75 | 1.8284 | 0.0021 |
| 0.1 | 1.0 | 1.9112 | 0.0016 |
| 0.25 | 0.0 | 1.5592 | 0.0024 |
| 0.25 | 0.25 | 1.6506 | 0.0024 |
| 0.25 | 0.5 | 1.7344 | 0.0026 |
| 0.25 | 0.75 | 1.8119 | 0.0024 |
| 0.25 | 1.0 | 1.8819 | 0.0018 |
| 0.5 | 0.0 | 1.6230 | 0.0027 |
| 0.5 | 0.25 | 1.6810 | 0.0031 |
| 0.5 | 0.5 | 1.7333 | 0.0026 |
| 0.5 | 0.75 | 1.7838 | 0.0026 |
| 0.5 | 1.0 | 1.8390 | 0.0017 |
| 0.75 | 0.0 | 1.6779 | 0.0032 |
| 0.75 | 0.25 | 1.7070 | 0.0025 |
| 0.75 | 0.5 | 1.7326 | 0.0024 |
| 0.75 | 0.75 | 1.7595 | 0.0025 |
| 0.75 | 1.0 | 1.7837 | 0.0024 |
| 1.0 | 0.0 | 1.7349 | 0.0027 |
| 1.0 | 0.25 | 1.7328 | 0.0027 |
| 1.0 | 0.5 | 1.7334 | 0.0023 |
| 1.0 | 0.75 | 1.7361 | 0.0026 |
| 1.0 | 1.0 | 1.7325 | 0.0025 |

P1 consistency: R(0,0) = 1.4766 vs exact Knuth-Moore 1.4766 (deterministic point): MET; corrected by bias_perfect(16) = +0.0624 -> 1.4142 (sqrt(2) = 1.4142)
P2 nullification (R(1,p) = R_b for all p, vs E1 random baseline): MET
  - p=0.0: R(1,p) = 1.7349 vs random baseline 1.7321 (4*combined s.e. = 0.0138) OK
  - p=0.25: R(1,p) = 1.7328 vs random baseline 1.7321 (4*combined s.e. = 0.0137) OK
  - p=0.5: R(1,p) = 1.7334 vs random baseline 1.7321 (4*combined s.e. = 0.0126) OK
  - p=0.75: R(1,p) = 1.7361 vs random baseline 1.7321 (4*combined s.e. = 0.0136) OK
  - p=1.0: R(1,p) = 1.7325 vs random baseline 1.7321 (4*combined s.e. = 0.0131) OK
P3 monotone in eps: NOT MET
  - p=0.0: monotone
  - p=0.25: monotone
  - p=0.5: violations [(0.25, 1.7343642555718772, 1.7333118158813703), (0.5, 1.7333118158813703, 1.7326175232768806)] (all within s.e.)
  - p=0.75: violations [(0.0, 1.8337917546295444, 1.8284125104682305), (0.1, 1.8284125104682305, 1.8119080835709043), (0.25, 1.8119080835709043, 1.7838050225416229), (0.5, 1.7838050225416229, 1.7595064932595492), (0.75, 1.7595064932595492, 1.7360579969737018)]
  - p=1.0: violations [(0.0, 1.930522063749925, 1.911169316240405), (0.1, 1.911169316240405, 1.8819357145443858), (0.25, 1.8819357145443858, 1.8390131770738303), (0.5, 1.8390131770738303, 1.783747144200451), (0.75, 1.783747144200451, 1.732469024366063)]
P4 robustness bound: NOT MET
  - eps=0.1, p=0.0: R = 1.5131 <= bound 1.5022 (+tol 0.0092) FAIL
  - eps=0.1, p=0.25: R = 1.6329 <= bound 1.6377 (+tol 0.0107) OK
  - eps=0.1, p=0.5: R = 1.7344 <= bound 1.7328 (+tol 0.0100) OK
  - eps=0.1, p=0.75: R = 1.8284 <= bound 1.8236 (+tol 0.0092) OK
  - eps=0.1, p=1.0: R = 1.9112 <= bound 1.9107 (+tol 0.0082) OK
  - eps=0.25, p=0.0: R = 1.5592 <= bound 1.5405 (+tol 0.0098) FAIL
  - eps=0.25, p=0.25: R = 1.6506 <= bound 1.6534 (+tol 0.0099) OK
  - eps=0.25, p=0.5: R = 1.7344 <= bound 1.7327 (+tol 0.0101) OK
  - eps=0.25, p=0.75: R = 1.8119 <= bound 1.8084 (+tol 0.0097) OK
  - eps=0.25, p=1.0: R = 1.8819 <= bound 1.8809 (+tol 0.0085) OK
  - eps=0.5, p=0.0: R = 1.6230 <= bound 1.6044 (+tol 0.0105) FAIL
  - eps=0.5, p=0.25: R = 1.6810 <= bound 1.6796 (+tol 0.0112) OK
  - eps=0.5, p=0.5: R = 1.7333 <= bound 1.7325 (+tol 0.0103) OK
  - eps=0.5, p=0.75: R = 1.7838 <= bound 1.7829 (+tol 0.0102) OK
  - eps=0.5, p=1.0: R = 1.8390 <= bound 1.8313 (+tol 0.0083) OK
  - eps=0.75, p=0.0: R = 1.6779 <= bound 1.6682 (+tol 0.0114) OK
  - eps=0.75, p=0.25: R = 1.7070 <= bound 1.7059 (+tol 0.0101) OK
  - eps=0.75, p=0.5: R = 1.7326 <= bound 1.7323 (+tol 0.0098) OK
  - eps=0.75, p=0.75: R = 1.7595 <= bound 1.7575 (+tol 0.0101) OK
  - eps=0.75, p=1.0: R = 1.7837 <= bound 1.7817 (+tol 0.0098) OK

**E4 verdict: NOT MET** (reported whether or not met; the p-dependence is data, not predicted)

