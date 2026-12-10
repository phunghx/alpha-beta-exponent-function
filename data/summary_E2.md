# E2 summary -- Theorem 2 (Mallows interpolation)

Design: Mallows theta in [0, 0.25, 0.5, 1, 2, 4, 8, 32] (0 = uniform endpoint, 32 = large-theta endpoint; standard parameterisation exp(-theta*d_K)), depth 14, 100 trees per point.

Finite-depth correction: theta=0 corrected with bias_random(14) (E1 random baseline, independent of E2); theta=32 corrected with the exact Knuth-Moore bias_perfect(14); interior thetas corrected with bias_random(14) (documented approximation).

## b = 2   (R_b = 1.6180, sqrt(b) = 1.4142, bias_random(14) = +0.1259 +- 0.0023, bias_perfect(14) = +0.0714)

| theta | mean exp | se | corrected |
|---|---|---|---|
| 0.0 | 1.7429 | 0.0026 | 1.6170 |
| 0.25 | 1.7312 | 0.0025 | 1.6053 |
| 0.5 | 1.7180 | 0.0025 | 1.5921 |
| 1.0 | 1.6940 | 0.0026 | 1.5681 |
| 2.0 | 1.6409 | 0.0024 | 1.5150 |
| 4.0 | 1.5612 | 0.0026 | 1.4353 |
| 8.0 | 1.4987 | 0.0011 | 1.3728 |
| 32.0 | 1.4856 | 0.0000 | 1.4142 |

monotone non-increasing in theta (corrected): NOT MET; violations: [(8.0, 1.372771884593168, 1.4142135623730954)]
endpoint theta=0: corrected 1.6170 vs R_b = 1.6180 (-0.06%) MET (< 2%)
endpoint theta=32.0: corrected 1.4142 vs sqrt(b) = 1.4142 (+0.00%) MET (< 2%)

**E2 verdict b=2: NOT MET**

## b = 3   (R_b = 2.1479, sqrt(b) = 1.7321, bias_random(14) = +0.1921 +- 0.0032, bias_perfect(14) = +0.0879)

| theta | mean exp | se | corrected |
|---|---|---|---|
| 0.0 | 2.3348 | 0.0031 | 2.1428 |
| 0.25 | 2.3268 | 0.0031 | 2.1347 |
| 0.5 | 2.3095 | 0.0029 | 2.1175 |
| 1.0 | 2.2753 | 0.0032 | 2.0832 |
| 2.0 | 2.2071 | 0.0033 | 2.0150 |
| 4.0 | 2.0795 | 0.0033 | 1.8874 |
| 8.0 | 1.9033 | 0.0024 | 1.7112 |
| 32.0 | 1.8199 | 0.0000 | 1.7321 |

monotone non-increasing in theta (corrected): NOT MET; violations: [(8.0, 1.7111736501621189, 1.7320534818769606)]
endpoint theta=0: corrected 2.1428 vs R_b = 2.1479 (-0.24%) MET (< 2%)
endpoint theta=32.0: corrected 1.7321 vs sqrt(b) = 1.7321 (+0.00%) MET (< 2%)

**E2 verdict b=3: NOT MET**

## b = 4   (R_b = 2.6297, sqrt(b) = 2.0000, bias_random(14) = +0.2429 +- 0.0037, bias_perfect(14) = +0.1015)

| theta | mean exp | se | corrected |
|---|---|---|---|
| 0.0 | 2.8725 | 0.0037 | 2.6297 |
| 0.25 | 2.8585 | 0.0033 | 2.6156 |
| 0.5 | 2.8351 | 0.0038 | 2.5922 |
| 1.0 | 2.8043 | 0.0038 | 2.5615 |
| 2.0 | 2.7217 | 0.0036 | 2.4788 |
| 4.0 | 2.5680 | 0.0035 | 2.3251 |
| 8.0 | 2.3219 | 0.0031 | 2.0791 |
| 32.0 | 2.1017 | 0.0001 | 2.0002 |

monotone non-increasing in theta (corrected): MET
endpoint theta=0: corrected 2.6297 vs R_b = 2.6297 (+0.00%) MET (< 2%)
endpoint theta=32.0: corrected 2.0002 vs sqrt(b) = 2.0000 (+0.01%) MET (< 2%)

**E2 verdict b=4: MET**

