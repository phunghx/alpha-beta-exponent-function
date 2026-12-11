# E4e: per-node reproduction as a function of the mixing weight

Post-review follow-up (not pre-registered); answers item 4 and question 5 of the
2026-12-11 simulated AIJ review (`REVIEW_pearl_aij_sim.md`). The E4 (d=16) and E4d (d=24)
b=2 safeguarded searches are re-run on the SAME trees (identical seeds, v2 BLAKE2b
stream) with per-node instrumentation: for every examined internal node, its role
(E exact / C cut / A all, at entry), whether the order used was best-first, and the
leaves read in its subtree during the search (the node's reproduction; a leaf is
counted in the reproduction of each examined ancestor whose subtree search read it,
and the root's reproduction is the total N_d). One row per tree; 64 trees per cell.

Design: b=2, depths 16 and 24, eps in {0, 0.25, 0.5, 0.75, 1}, p in {0, 0.5, 1},
seeds csvlog.seed(4600000, 4, b[, depth], eps, p, rep), rep=0..63 (the E4/E4d rep
range; the d=16 keys carry no depth, the d=24 keys carry it). The per-tree leaf
counts match the canonical E4/E4d rows exactly (checked at run time on host-02).

q = eps/2 + (1-eps)(1-p) is the per-node probability of the best-first (value)
order at b=2: the safeguard's random permutation is best-first with probability
1/2, and the advice slot is best-first with probability (1-eps)(1-p).

## Depth 16

| eps | p | q | frac_bf | m_BF | m_NB | m_all | exponent |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 1.0000 | 1.0000+-0.0000 | 6.4940+-0.0000 | n/a | 6.4940+-0.0000 | 1.4766+-0.0000 |
| 0.25 | 0 | 0.8750 | 0.8760+-0.0008 | 7.5263+-0.0400 | 10.1213+-0.2544 | 7.8485+-0.0155 | 1.5592+-0.0024 |
| 0.5 | 0 | 0.7500 | 0.7494+-0.0008 | 8.3805+-0.0694 | 10.2974+-0.1759 | 8.8617+-0.0157 | 1.6230+-0.0027 |
| 0.75 | 0 | 0.6250 | 0.6252+-0.0009 | 8.8739+-0.1067 | 10.9909+-0.1605 | 9.6660+-0.0147 | 1.6779+-0.0032 |
| 1 | 0 | 0.5000 | 0.4997+-0.0006 | 9.3269+-0.1272 | 11.6741+-0.1174 | 10.5028+-0.0117 | 1.7349+-0.0027 |
| 0 | 0.5 | 0.5000 | 0.4997+-0.0006 | 9.4351+-0.1190 | 11.5666+-0.1153 | 10.5013+-0.0100 | 1.7329+-0.0025 |
| 0.25 | 0.5 | 0.5000 | 0.5011+-0.0006 | 9.3534+-0.1344 | 11.6476+-0.1268 | 10.5006+-0.0131 | 1.7344+-0.0026 |
| 0.5 | 0.5 | 0.5000 | 0.4998+-0.0006 | 9.4344+-0.1218 | 11.5801+-0.1116 | 10.5072+-0.0114 | 1.7333+-0.0026 |
| 0.75 | 0.5 | 0.5000 | 0.5011+-0.0006 | 9.3251+-0.1052 | 11.6660+-0.0992 | 10.4931+-0.0097 | 1.7326+-0.0024 |
| 1 | 0.5 | 0.5000 | 0.5003+-0.0005 | 9.3253+-0.1107 | 11.7053+-0.1011 | 10.5154+-0.0106 | 1.7334+-0.0023 |
| 0 | 1 | 0.0000 | 0.0000+-0.0000 | n/a | 14.0297+-0.0062 | 14.0297+-0.0062 | 1.9305+-0.0009 |
| 0.25 | 1 | 0.1250 | 0.1251+-0.0002 | 11.3451+-0.4317 | 13.3594+-0.0604 | 13.1097+-0.0056 | 1.8819+-0.0018 |
| 0.5 | 1 | 0.2500 | 0.2499+-0.0004 | 10.2088+-0.2268 | 12.8779+-0.0736 | 12.2105+-0.0064 | 1.8390+-0.0017 |
| 0.75 | 1 | 0.3750 | 0.3757+-0.0005 | 9.9424+-0.1560 | 12.2011+-0.0902 | 11.3526+-0.0084 | 1.7837+-0.0024 |
| 1 | 1 | 0.5000 | 0.5003+-0.0006 | 9.4810+-0.1160 | 11.5414+-0.1087 | 10.5095+-0.0108 | 1.7325+-0.0025 |

Check (i): frac_bf = q. Max deviation 1.78 SE (worst cell eps=0.25, p=0.5); PASS (<= 3 SE).

Check (ii), pre-registered affine fit: m_all = 13.9601 -6.9142 q (weighted OLS over the 7 pooled interior q values; the pure endpoints q=0 and q=1 are reported separately). Residuals at all nine q (leaves/node; SE): q=0.000: +0.0696 (+11.2 SE); q=0.125: +0.0139 (+2.5 SE); q=0.250: -0.0211 (-3.3 SE); q=0.375: -0.0147 (-1.8 SE); q=0.500: +0.0012 (+0.3 SE); q=0.625: +0.0273 (+1.9 SE); q=0.750: +0.0873 (+5.6 SE); q=0.875: -0.0617 (-4.0 SE); q=1.000: -0.5519 (pure, SE=0). Max |residual| 0.5519 leaves/node; interior q beyond 2 SE: q=0.125, q=0.250, q=0.750, q=0.875. FAIL -- m_all is not affine in q.

Refined one-dimensional statement: m_all is a smooth, strictly decreasing, single-variable function of q over the 9 distinct q values; every adjacent drop exceeds 109 combined SE (smallest: q=0.000 -> 0.125, -0.9200 = -109.5 SE). PASS.

Per-order costs by q (pooled over the cells at each q):

| q | cells | m_BF | m_NB | m_NB - m_BF |
|---|---|---|---|---|
| 0.000 | 1 | n/a | 14.0297+-0.0062 | n/a |
| 0.125 | 1 | 11.3451+-0.4317 | 13.3594+-0.0604 | 2.0142 |
| 0.250 | 1 | 10.2088+-0.2268 | 12.8779+-0.0736 | 2.6691 |
| 0.375 | 1 | 9.9424+-0.1560 | 12.2011+-0.0902 | 2.2587 |
| 0.500 | 7 | 9.3830+-0.0450 | 11.6259+-0.0421 | 2.2428 |
| 0.625 | 1 | 8.8739+-0.1067 | 10.9909+-0.1605 | 2.1170 |
| 0.750 | 1 | 8.3805+-0.0694 | 10.2974+-0.1759 | 1.9169 |
| 0.875 | 1 | 7.5263+-0.0400 | 10.1213+-0.2544 | 2.5949 |
| 1.000 | 1 | 6.4940+-0.0000 | n/a | n/a |

m_BF(q) and m_NB(q) are not constant: both rise as q falls, because a node's window, and hence the size of the subtree its search reads, depends on the order used at its ancestors and siblings (the pre-registered constant-cost/window-distribution confound, now measured).

Check (iii): the 7 cells with q = 1/2 (pure random order, and the five mixed laws that realize it) homogeneous; max pairwise deviation 1.58 SE over 448 trees; PASS (<= 2 SE).

Role decomposition by q (pooled; share = fraction of examined nodes, m = leaves per node of that role):

| q | share E | share C | share A | m_E | m_C | m_A |
|---|---|---|---|---|---|---|
| 0.000 | 0.131 | 0.575 | 0.295 | 56.875 | 7.689 | 7.482 |
| 0.125 | 0.126 | 0.571 | 0.303 | 52.136 | 7.472 | 7.596 |
| 0.250 | 0.121 | 0.568 | 0.311 | 49.012 | 7.061 | 7.419 |
| 0.375 | 0.124 | 0.560 | 0.316 | 42.708 | 6.762 | 7.408 |
| 0.500 | 0.122 | 0.555 | 0.323 | 38.139 | 6.417 | 7.313 |
| 0.625 | 0.118 | 0.551 | 0.331 | 33.994 | 6.081 | 7.274 |
| 0.750 | 0.110 | 0.550 | 0.340 | 30.060 | 5.811 | 7.201 |
| 0.875 | 0.082 | 0.561 | 0.358 | 31.044 | 5.203 | 6.782 |
| 1.000 | 0.013 | 0.595 | 0.392 | 110.562 | 4.447 | 6.227 |

## Depth 24

| eps | p | q | frac_bf | m_BF | m_NB | m_all | exponent |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 1.0000 | 1.0000+-0.0000 | 9.6124+-0.0000 | n/a | 9.6124+-0.0000 | 1.4556+-0.0000 |
| 0.25 | 0 | 0.8750 | 0.8753+-0.0002 | 11.0676+-0.0435 | 14.7122+-0.2595 | 11.5221+-0.0122 | 1.5349+-0.0014 |
| 0.5 | 0 | 0.7500 | 0.7501+-0.0001 | 11.9749+-0.0682 | 15.1965+-0.1767 | 12.7796+-0.0103 | 1.5925+-0.0015 |
| 0.75 | 0 | 0.6250 | 0.6251+-0.0001 | 12.6157+-0.0952 | 16.1629+-0.1401 | 13.9460+-0.0098 | 1.6492+-0.0017 |
| 1 | 0 | 0.5000 | 0.4999+-0.0001 | 13.4280+-0.1158 | 16.8917+-0.1071 | 15.1600+-0.0064 | 1.7020+-0.0015 |
| 0 | 0.5 | 0.5000 | 0.5001+-0.0001 | 13.4993+-0.1269 | 16.8323+-0.1173 | 15.1658+-0.0065 | 1.6996+-0.0018 |
| 0.25 | 0.5 | 0.5000 | 0.4999+-0.0001 | 13.4578+-0.1212 | 16.8704+-0.1123 | 15.1643+-0.0065 | 1.7004+-0.0017 |
| 0.5 | 0.5 | 0.5000 | 0.5001+-0.0001 | 13.3955+-0.1259 | 16.9269+-0.1163 | 15.1611+-0.0061 | 1.7009+-0.0017 |
| 0.75 | 0.5 | 0.5000 | 0.4999+-0.0001 | 13.3514+-0.1164 | 16.9641+-0.1086 | 15.1580+-0.0058 | 1.7029+-0.0015 |
| 1 | 0.5 | 0.5000 | 0.5000+-0.0001 | 13.4910+-0.1185 | 16.8490+-0.1094 | 15.1697+-0.0060 | 1.6986+-0.0016 |
| 0 | 1 | 0.0000 | 0.0000+-0.0000 | n/a | 20.5838+-0.0014 | 20.5838+-0.0014 | 1.9079+-0.0006 |
| 0.25 | 1 | 0.1250 | 0.1250+-0.0000 | 15.2171+-0.3211 | 19.7125+-0.0455 | 19.1506+-0.0016 | 1.8581+-0.0010 |
| 0.5 | 1 | 0.2500 | 0.2500+-0.0000 | 14.8311+-0.2126 | 18.7489+-0.0692 | 17.7695+-0.0030 | 1.8040+-0.0013 |
| 0.75 | 1 | 0.3750 | 0.3750+-0.0001 | 14.1281+-0.1719 | 17.8226+-0.0985 | 16.4371+-0.0044 | 1.7521+-0.0016 |
| 1 | 1 | 0.5000 | 0.5001+-0.0001 | 13.5395+-0.1276 | 16.7997+-0.1187 | 15.1693+-0.0066 | 1.6988+-0.0016 |

Check (i): frac_bf = q. Max deviation 2.10 SE (worst cell eps=0.25, p=0); PASS (<= 3 SE).

Check (ii), pre-registered affine fit: m_all = 20.4434 -10.5108 q (weighted OLS over the 7 pooled interior q values; the pure endpoints q=0 and q=1 are reported separately). Residuals at all nine q (leaves/node; SE): q=0.000: +0.1404 (+98.1 SE); q=0.125: +0.0211 (+13.0 SE); q=0.250: -0.0462 (-15.4 SE); q=0.375: -0.0647 (-14.6 SE); q=0.500: -0.0240 (-10.1 SE); q=0.625: +0.0719 (+7.3 SE); q=0.750: +0.2193 (+21.4 SE); q=0.875: +0.2757 (+22.6 SE); q=1.000: -0.3202 (pure, SE=0). Max |residual| 0.3202 leaves/node; interior q beyond 2 SE: q=0.125, q=0.250, q=0.375, q=0.500, q=0.625, q=0.750, q=0.875. FAIL -- m_all is not affine in q.

Refined one-dimensional statement: m_all is a smooth, strictly decreasing, single-variable function of q over the 9 distinct q values; every adjacent drop exceeds 663 combined SE (smallest: q=0.000 -> 0.125, -1.4332 = -662.9 SE). PASS.

Per-order costs by q (pooled over the cells at each q):

| q | cells | m_BF | m_NB | m_NB - m_BF |
|---|---|---|---|---|
| 0.000 | 1 | n/a | 20.5838+-0.0014 | n/a |
| 0.125 | 1 | 15.2171+-0.3211 | 19.7125+-0.0455 | 4.4954 |
| 0.250 | 1 | 14.8311+-0.2126 | 18.7489+-0.0692 | 3.9177 |
| 0.375 | 1 | 14.1281+-0.1719 | 17.8226+-0.0985 | 3.6945 |
| 0.500 | 7 | 13.4518+-0.0458 | 16.8763+-0.0424 | 3.4245 |
| 0.625 | 1 | 12.6157+-0.0952 | 16.1629+-0.1401 | 3.5471 |
| 0.750 | 1 | 11.9749+-0.0682 | 15.1965+-0.1767 | 3.2215 |
| 0.875 | 1 | 11.0676+-0.0435 | 14.7122+-0.2595 | 3.6446 |
| 1.000 | 1 | 9.6124+-0.0000 | n/a | n/a |

m_BF(q) and m_NB(q) are not constant: both rise as q falls, because a node's window, and hence the size of the subtree its search reads, depends on the order used at its ancestors and siblings (the pre-registered constant-cost/window-distribution confound, now measured).

Check (iii): the 7 cells with q = 1/2 (pure random order, and the five mixed laws that realize it) homogeneous; max pairwise deviation 1.94 SE over 448 trees; PASS (<= 2 SE).

Role decomposition by q (pooled; share = fraction of examined nodes, m = leaves per node of that role):

| q | share E | share C | share A | m_E | m_C | m_A |
|---|---|---|---|---|---|---|
| 0.000 | 0.027 | 0.634 | 0.339 | 281.780 | 13.220 | 13.234 |
| 0.125 | 0.029 | 0.626 | 0.346 | 244.338 | 12.386 | 12.825 |
| 0.250 | 0.032 | 0.617 | 0.351 | 194.025 | 11.650 | 12.508 |
| 0.375 | 0.037 | 0.607 | 0.357 | 154.840 | 10.831 | 12.052 |
| 0.500 | 0.043 | 0.596 | 0.361 | 118.784 | 10.101 | 11.643 |
| 0.625 | 0.049 | 0.586 | 0.365 | 91.611 | 9.385 | 11.254 |
| 0.750 | 0.056 | 0.576 | 0.368 | 67.689 | 8.753 | 10.968 |
| 0.875 | 0.052 | 0.573 | 0.375 | 57.662 | 8.081 | 10.653 |
| 1.000 | 0.001 | 0.600 | 0.399 | 1193.375 | 7.016 | 10.032 |

## Verdict

Depth 16: (i) pass, (ii) FAIL, (iii) pass -- partially supported: the pre-registered affine form of check (ii) is not met (m_all is a smooth, slightly non-affine, strictly decreasing function of q); the one-dimensional account itself holds, in the refined single-variable form (checks (i) and (iii), and the monotone curve).
Depth 24: (i) pass, (ii) FAIL, (iii) pass -- partially supported: the pre-registered affine form of check (ii) is not met (m_all is a smooth, slightly non-affine, strictly decreasing function of q); the one-dimensional account itself holds, in the refined single-variable form (checks (i) and (iii), and the monotone curve).

