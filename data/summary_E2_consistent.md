# E2 consistent-correction re-report (reviewer item 5)

Same data as E2 (depth 14, 100 trees per point).  Every theta is corrected with bias_random(14), the random-ordering baseline bias measured on the E1 rows at depth 14 -- one consistent correction, no switch at the perfect endpoint.  The pre-registered protocol (switch at theta=32) is unchanged and remains the record of the pre-registered verdict.

## b = 2   (bias_random(14) = +0.1259, bias_perfect(14) = +0.0714, gap +0.0545)

| theta | mean exp | se | corrected (consistent bias_random) | corrected (pre-registered switch) |
|---|---|---|---|---|
| 0.0 | 1.7429 | 0.0026 | 1.6170 | 1.6170 |
| 0.25 | 1.7312 | 0.0025 | 1.6053 | 1.6053 |
| 0.5 | 1.7180 | 0.0025 | 1.5921 | 1.5921 |
| 1.0 | 1.6940 | 0.0026 | 1.5681 | 1.5681 |
| 2.0 | 1.6409 | 0.0024 | 1.5150 | 1.5150 |
| 4.0 | 1.5612 | 0.0026 | 1.4353 | 1.4353 |
| 8.0 | 1.4987 | 0.0011 | 1.3728 | 1.3728 |
| 32.0 | 1.4856 | 0.0000 | 1.3597 | 1.4142 |

consistent-correction series monotone non-increasing in theta: MET
note: under the consistent correction the theta=32 endpoint is 1.3597 (offset from sqrt(b)=1.4142 by -0.0545, i.e. the known bias_random - bias_perfect gap), which is why the pre-registered protocol used the exact perfect bias there.

## b = 3   (bias_random(14) = +0.1921, bias_perfect(14) = +0.0879, gap +0.1042)

| theta | mean exp | se | corrected (consistent bias_random) | corrected (pre-registered switch) |
|---|---|---|---|---|
| 0.0 | 2.3348 | 0.0031 | 2.1428 | 2.1428 |
| 0.25 | 2.3268 | 0.0031 | 2.1347 | 2.1347 |
| 0.5 | 2.3095 | 0.0029 | 2.1175 | 2.1175 |
| 1.0 | 2.2753 | 0.0032 | 2.0832 | 2.0832 |
| 2.0 | 2.2071 | 0.0033 | 2.0150 | 2.0150 |
| 4.0 | 2.0795 | 0.0033 | 1.8874 | 1.8874 |
| 8.0 | 1.9033 | 0.0024 | 1.7112 | 1.7112 |
| 32.0 | 1.8199 | 0.0000 | 1.6279 | 1.7321 |

consistent-correction series monotone non-increasing in theta: MET
note: under the consistent correction the theta=32 endpoint is 1.6279 (offset from sqrt(b)=1.7321 by -0.1042, i.e. the known bias_random - bias_perfect gap), which is why the pre-registered protocol used the exact perfect bias there.

## b = 4   (bias_random(14) = +0.2429, bias_perfect(14) = +0.1015, gap +0.1413)

| theta | mean exp | se | corrected (consistent bias_random) | corrected (pre-registered switch) |
|---|---|---|---|---|
| 0.0 | 2.8725 | 0.0037 | 2.6297 | 2.6297 |
| 0.25 | 2.8585 | 0.0033 | 2.6156 | 2.6156 |
| 0.5 | 2.8351 | 0.0038 | 2.5922 | 2.5922 |
| 1.0 | 2.8043 | 0.0038 | 2.5615 | 2.5615 |
| 2.0 | 2.7217 | 0.0036 | 2.4788 | 2.4788 |
| 4.0 | 2.5680 | 0.0035 | 2.3251 | 2.3251 |
| 8.0 | 2.3219 | 0.0031 | 2.0791 | 2.0791 |
| 32.0 | 2.1017 | 0.0001 | 1.8589 | 2.0002 |

consistent-correction series monotone non-increasing in theta: MET
note: under the consistent correction the theta=32 endpoint is 1.8589 (offset from sqrt(b)=2.0000 by -0.1411, i.e. the known bias_random - bias_perfect gap), which is why the pre-registered protocol used the exact perfect bias there.

