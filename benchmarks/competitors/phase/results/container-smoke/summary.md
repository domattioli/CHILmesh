# Phase campaign phase-container-smoke

block 0..0 warm-up discarded; first 5 accepted of blocks 1..6; sentinel drift limit 10% with 2 immediate retries
Attempts by status: {'rejected-drift': 353, 'ok': 302, 'failed': 21}; steal jiffies over all attempts: 1593.
Staging: /dev/shm/chilmesh-phase (tmpfs).

## Data-ready (P1-P4) and query-ready (P1-P5q) medians, ms

| mesh | N | adcircpy data | adcircpy-nocrs data | chilmesh-cpp data | chilmesh-python data | chilmesh-legacy data | adcircpy query | adcircpy-nocrs query | chilmesh-cpp query | chilmesh-python query | chilmesh-legacy query |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 1024 | 928.80* | 11.66* | 5.38* | 5.12* | 6.51* | no equivalent | no equivalent | 20.69* | 19.79* | no equivalent |
| uniform_3k | 3025 | 1030.88* | 13.50* | 13.58* | 13.83* | 20.16* | no equivalent | no equivalent | 30.56* | 36.37* | no equivalent |
| uniform_10k | 10000 | 860.50* | 29.01* | 42.30* | 42.93* | 59.59* | no equivalent | no equivalent | 64.50* | 65.21* | no equivalent |
| uniform_50k | 50176 | 1006.49* | 151.32* | 252.15* | 249.55* | 428.31* | no equivalent | no equivalent | 311.95* | 301.77* | no equivalent |
| uniform_100k | 99856 | 1067.39* | 291.69* | 521.86* | 572.56* | 784.86* | no equivalent | no equivalent | 632.08* | 679.96* | no equivalent |
| uniform_273k | 272484 | 1796.48* | 724.22* | 1812.99* | 1801.08* | 2514.90* | no equivalent | no equivalent | 2109.55* | 2083.63* | no equivalent |
| uniform_1m | 1000000 | 3614.66* | 2709.85* | 6881.13* | 6933.48* | 8838.17* | no equivalent | no equivalent | 7980.21* | 8102.39* | no equivalent |
| irregular_100k | 99856 | 1139.90* | 332.81* | rejected | rejected | rejected | no equivalent | no equivalent | rejected | rejected | rejected |
| bseg2_3k | 3025 | 994.80* | 12.71* | 13.06* | 14.33* | 18.09* | no equivalent | no equivalent | 29.36* | 31.22* | no equivalent |
| bseg16_3k | 3025 | 858.30* | 16.24* | 18.87* | 15.07* | 18.68* | no equivalent | no equivalent | 36.74* | 31.44* | no equivalent |
| bseg64_3k | 3025 | 884.52* | 16.73* | 19.98* | 20.01* | 19.68* | no equivalent | no equivalent | 42.15* | 43.32* | no equivalent |

`*` = a phase or data-ready IQR/median over 3%; `rejected` = no accepted attempt (see reasons).

## Per-phase wall medians, ms (fused phases marked f)

### adcircpy

| mesh | P1 | P2 | P3 | P4 | P5 | P5q | P6 | P7 | RSS growth P1..P7 (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 927.81 f | 0.22 | 0.56 | 0.28 | n/e | n/e | n/e | n/e | 13.9 / 0.0 / 0.1 / 0.0 |
| uniform_3k | 1029.59 f | 0.19 | 0.84 | 0.36 | n/e | n/e | n/e | n/e | 14.7 / 0.0 / 0.1 / 0.0 |
| uniform_10k | 858.05 f | 0.21 | 1.85 | 0.39 | n/e | n/e | n/e | n/e | 17.6 / 0.0 / 0.1 / 0.0 |
| uniform_50k | 989.96 f | 0.86 | 13.34 | 0.65 | n/e | n/e | n/e | n/e | 39.2 / 0.0 / 2.4 / 0.0 |
| uniform_100k | 1045.09 f | 1.30 | 22.85 | 0.68 | n/e | n/e | n/e | n/e | 62.9 / 0.0 / 10.8 / 0.0 |
| uniform_273k | 1704.26 f | 3.50 | 87.38 | 1.23 | n/e | n/e | n/e | n/e | 190.5 / 0.0 / 23.9 / 0.0 |
| uniform_1m | 3313.93 f | 12.65 | 300.46 | 1.54 | n/e | n/e | n/e | n/e | 639.9 / 22.9 / 245.6 / 0.0 |
| irregular_100k | 1105.55 f | 1.16 | 30.66 | 0.75 | n/e | n/e | n/e | n/e | 66.7 / 0.0 / 13.9 / 0.0 |
| bseg2_3k | 992.88 f | 0.25 | 1.02 | 0.25 | n/e | n/e | n/e | n/e | 14.6 / 0.0 / 0.1 / 0.0 |
| bseg16_3k | 856.59 f | 0.24 | 0.97 | 0.75 | n/e | n/e | n/e | n/e | 14.7 / 0.0 / 0.1 / 0.0 |
| bseg64_3k | 881.69 f | 0.20 | 0.87 | 1.76 | n/e | n/e | n/e | n/e | 14.6 / 0.0 / 0.1 / 0.0 |

### adcircpy-nocrs

| mesh | P1 | P2 | P3 | P4 | P5 | P5q | P6 | P7 | RSS growth P1..P7 (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 10.47 f | 0.25 | 0.65 | 0.28 | n/e | n/e | n/e | n/e | 2.0 / 0.0 / 0.1 / 0.0 |
| uniform_3k | 12.25 f | 0.18 | 0.77 | 0.31 | n/e | n/e | n/e | n/e | 4.0 / 0.0 / 0.1 / 0.0 |
| uniform_10k | 26.95 f | 0.22 | 1.85 | 0.37 | n/e | n/e | n/e | n/e | 12.3 / 0.0 / 0.1 / 0.0 |
| uniform_50k | 138.76 f | 0.79 | 12.40 | 0.63 | n/e | n/e | n/e | n/e | 39.3 / 0.0 / 0.4 / 0.0 |
| uniform_100k | 271.33 f | 0.99 | 20.86 | 0.55 | n/e | n/e | n/e | n/e | 62.8 / 0.0 / 6.9 / 0.0 |
| uniform_273k | 650.50 f | 3.46 | 69.76 | 0.94 | n/e | n/e | n/e | n/e | 190.4 / 0.0 / 19.5 / 0.0 |
| uniform_1m | 2396.22 f | 15.33 | 296.96 | 1.34 | n/e | n/e | n/e | n/e | 639.9 / 26.4 / 248.6 / 0.0 |
| irregular_100k | 298.13 f | 1.07 | 29.08 | 0.75 | n/e | n/e | n/e | n/e | 66.5 / 0.0 / 10.6 / 0.0 |
| bseg2_3k | 11.61 f | 0.23 | 0.73 | 0.19 | n/e | n/e | n/e | n/e | 4.0 / 0.0 / 0.1 / 0.0 |
| bseg16_3k | 14.45 f | 0.25 | 0.97 | 0.69 | n/e | n/e | n/e | n/e | 4.0 / 0.0 / 0.1 / 0.0 |
| bseg64_3k | 13.57 f | 0.23 | 1.03 | 1.93 | n/e | n/e | n/e | n/e | 4.0 / 0.0 / 0.1 / 0.0 |

### chilmesh-cpp

| mesh | P1 | P2 | P3 | P4 | P5 | P5q | P6 | P7 | RSS growth P1..P7 (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 0.29 | 0.71 | 4.33 | 0.08 | 0.88 | 14.43 | 11.81 | 1.47 | 0.2 / 0.0 / 0.6 / 0.0 / 0.2 / 0.2 / 3.9 / 0.2 |
| uniform_3k | 0.66 | 2.03 | 10.74 | 0.15 | 2.35 | 14.63 | 31.77 | 3.41 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.2 / 10.5 / 0.2 |
| uniform_10k | 2.06 | 6.46 | 33.62 | 0.16 | 8.25 | 13.94 | 145.90 | 11.03 | 2.7 / 0.2 / 4.6 / 0.0 / 1.9 / 0.2 / 36.3 / 0.2 |
| uniform_50k | 10.22 | 33.03 | 203.08 | 0.33 | 45.53 | 16.51 | 729.32 | 52.25 | 13.8 / 1.2 / 23.8 / 0.0 / 7.0 / 0.2 / 190.8 / 0.2 |
| uniform_100k | 19.61 | 65.59 | 435.29 | 0.40 | 94.50 | 17.75 | 1607.44 | 107.61 | 27.1 / 2.3 / 47.3 / 0.0 / 13.9 / 0.1 / 382.0 / 0.2 |
| uniform_273k | 57.12 | 180.22 | 1572.27 | 0.77 | 267.97 | 15.84 | 5190.48 | 304.75 | 73.3 / 6.2 / 123.6 / 0.0 / 40.3 / 0.1 / 1050.8 / 0.2 |
| uniform_1m | 218.57 | 721.29 | 5948.94 | 1.02 | 1083.92 | 18.53 | 23466.06 | 1307.00 | 268.3 / 22.9 / 446.1 / 0.0 / 132.4 / 0.2 / 3933.0 / 228.2 |
| irregular_100k | rejected: P3: ValueError: fort.14 element 190611 references node id(s) [256398, 256602]; valid ids are 1..99856 |
| bseg2_3k | 0.61 | 2.01 | 10.29 | 0.11 | 2.39 | 13.92 | 31.00 | 3.34 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.1 / 10.5 / 0.2 |
| bseg16_3k | 0.80 | 2.90 | 14.87 | 0.20 | 2.74 | 15.15 | 32.59 | 3.46 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.2 / 10.5 / 0.2 |
| bseg64_3k | 0.90 | 3.07 | 15.65 | 0.35 | 3.11 | 18.83 | 46.20 | 4.73 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.1 / 10.5 / 0.2 |

### chilmesh-python

| mesh | P1 | P2 | P3 | P4 | P5 | P5q | P6 | P7 | RSS growth P1..P7 (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 0.22 | 0.70 | 4.13 | 0.09 | 0.96 | 13.73 | 10.92 | 1.38 | 0.2 / 0.0 / 0.6 / 0.0 / 0.2 / 0.1 / 3.6 / 0.4 |
| uniform_3k | 0.82 | 2.05 | 11.29 | 0.12 | 2.60 | 19.72 | 36.44 | 3.96 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.1 / 10.3 / 0.4 |
| uniform_10k | 2.03 | 6.61 | 33.77 | 0.16 | 8.33 | 14.26 | 140.72 | 10.95 | 2.7 / 0.2 / 4.6 / 0.0 / 1.9 / 0.2 / 37.2 / 0.4 |
| uniform_50k | 12.98 | 32.74 | 203.37 | 0.27 | 43.30 | 14.65 | 759.37 | 55.05 | 13.8 / 1.2 / 23.7 / 0.0 / 7.0 / 0.1 / 190.6 / 0.5 |
| uniform_100k | 26.28 | 67.93 | 474.54 | 0.37 | 92.91 | 15.73 | 1509.40 | 111.76 | 27.1 / 2.3 / 47.3 / 0.0 / 13.9 / 0.2 / 382.9 / 0.5 |
| uniform_273k | 63.87 | 202.72 | 1545.97 | 0.66 | 268.75 | 16.59 | 4957.86 | 353.56 | 73.3 / 6.2 / 123.6 / 0.0 / 40.3 / 0.2 / 1052.8 / 0.5 |
| uniform_1m | 233.13 | 674.07 | 5891.19 | 1.29 | 1119.03 | 19.70 | 17538.16 | 1177.12 | 268.3 / 22.9 / 446.3 / 0.0 / 132.4 / 0.1 / 3874.6 / 380.6 |
| irregular_100k | rejected: P3: ValueError: fort.14 element 190611 references node id(s) [256398, 256602]; valid ids are 1..99856 |
| bseg2_3k | 0.80 | 2.07 | 11.27 | 0.11 | 2.40 | 13.96 | 32.01 | 3.41 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.2 / 10.3 / 0.4 |
| bseg16_3k | 0.90 | 2.89 | 11.00 | 0.20 | 2.44 | 14.02 | 30.95 | 3.39 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.2 / 10.3 / 0.4 |
| bseg64_3k | 0.90 | 2.97 | 15.72 | 0.42 | 3.23 | 20.07 | 32.08 | 3.57 | 0.8 / 0.1 / 1.9 / 0.0 / 0.3 / 0.2 / 10.3 / 0.4 |

### chilmesh-legacy

| mesh | P1 | P2 | P3 | P4 | P5 | P5q | P6 | P7 | RSS growth P1..P7 (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform_1k | 6.42 f | 0.00 | 0.04 | 0.04 | — | — | — | — | 1.1 / 0.0 / 0.0 / 0.0 |
| uniform_3k | 19.98 f | 0.01 | 0.09 | 0.07 | — | — | — | — | 3.2 / 0.0 / 0.0 / 0.0 |
| uniform_10k | 59.25 f | 0.01 | 0.30 | 0.07 | — | — | — | — | 7.5 / 0.0 / 0.1 / 0.0 |
| uniform_50k | 426.49 f | 0.01 | 1.64 | 0.18 | — | — | — | — | 38.7 / 0.0 / 0.0 / 0.0 |
| uniform_100k | 782.36 f | 0.01 | 2.75 | 0.16 | — | — | — | — | 76.7 / 0.0 / 0.0 / 0.0 |
| uniform_273k | 2506.54 f | 0.01 | 8.31 | 0.24 | — | — | — | — | 203.1 / 0.0 / 5.2 / 0.0 |
| uniform_1m | 8798.16 f | 0.01 | 39.89 | 0.47 | — | — | — | — | 737.5 / 0.0 / 60.9 / 0.0 |
| irregular_100k | rejected: P1: ValueError: fort.14 element 190611 references node id(s) [256398, 256602]; valid ids are 1..99856 |
| bseg2_3k | 17.96 f | 0.00 | 0.09 | 0.05 | — | — | — | — | 3.2 / 0.0 / 0.0 / 0.0 |
| bseg16_3k | 18.51 f | 0.00 | 0.09 | 0.09 | — | — | — | — | 3.2 / 0.0 / 0.0 / 0.0 |
| bseg64_3k | 19.47 f | 0.00 | 0.10 | 0.16 | — | — | — | — | 3.2 / 0.0 / 0.0 / 0.0 |

## Fits t = a + b*N (uniform series, medians)

| tool | phase | a (ms) | b (us/node) | R^2 | log-log slope |
|---|---|---:|---:|---:|---:|
| adcircpy | P1 | 912.4 ± 44.3 | 2.424 ± 0.112 | 0.9894 | 0.154 |
| adcircpy | P2 | 0.1 ± 0.0 | 0.012 ± 0.000 | 0.9998 | 0.617 |
| adcircpy | P3 | -1.0 ± 1.8 | 0.302 ± 0.004 | 0.9989 | 0.959 |
| adcircpy | P4 | 0.5 ± 0.1 | 0.001 ± 0.000 | 0.7929 | 0.252 |
| adcircpy | data_ready | 912.7 ± 46.3 | 2.726 ± 0.118 | 0.9908 | 0.165 |
| adcircpy-nocrs | P1 | 11.7 ± 5.5 | 2.384 ± 0.014 | 0.9998 | 0.83 |
| adcircpy-nocrs | P2 | -0.1 ± 0.2 | 0.015 ± 0.000 | 0.9957 | 0.615 |
| adcircpy-nocrs | P3 | -3.5 ± 2.3 | 0.298 ± 0.006 | 0.9981 | 0.932 |
| adcircpy-nocrs | P4 | 0.4 ± 0.1 | 0.001 ± 0.000 | 0.8578 | 0.229 |
| adcircpy-nocrs | data_ready | 7.8 ± 5.2 | 2.699 ± 0.013 | 0.9999 | 0.832 |
| chilmesh-cpp | P1 | -0.8 ± 0.5 | 0.219 ± 0.001 | 0.9998 | 0.97 |
| chilmesh-cpp | P2 | -3.9 ± 2.9 | 0.722 ± 0.007 | 0.9995 | 1.004 |
| chilmesh-cpp | P3 | -57.4 ± 27.7 | 5.993 ± 0.070 | 0.9993 | 1.069 |
| chilmesh-cpp | P4 | 0.2 ± 0.1 | 0.001 ± 0.000 | 0.8047 | 0.37 |
| chilmesh-cpp | P5 | -8.1 ± 4.9 | 1.086 ± 0.012 | 0.9993 | 1.041 |
| chilmesh-cpp | P5q | 15.2 ± 0.6 | 0.003 ± 0.001 | 0.5162 | 0.037 |
| chilmesh-cpp | P6 | -385.4 ± 223.7 | 23.584 ± 0.568 | 0.9971 | 1.106 |
| chilmesh-cpp | P7 | -13.3 ± 9.3 | 1.309 ± 0.023 | 0.9984 | 0.989 |
| chilmesh-cpp | data_ready | -59.8 ± 28.7 | 6.925 ± 0.073 | 0.9994 | 1.055 |
| chilmesh-cpp | query_ready | -51.6 ± 31.1 | 8.013 ± 0.079 | 0.9995 | 0.892 |
| chilmesh-python | P1 | 0.7 ± 0.6 | 0.233 ± 0.001 | 0.9998 | 1.008 |
| chilmesh-python | P2 | 2.3 ± 3.5 | 0.676 ± 0.009 | 0.9991 | 1.004 |
| chilmesh-python | P3 | -50.2 ± 21.5 | 5.928 ± 0.055 | 0.9996 | 1.071 |
| chilmesh-python | P4 | 0.2 ± 0.0 | 0.001 ± 0.000 | 0.9527 | 0.386 |
| chilmesh-python | P5 | -10.8 ± 6.6 | 1.122 ± 0.017 | 0.9989 | 1.028 |
| chilmesh-python | P5q | 15.5 ± 1.0 | 0.004 ± 0.002 | 0.3632 | 0.025 |
| chilmesh-python | P6 | -52.1 ± 60.2 | 17.624 ± 0.153 | 0.9996 | 1.075 |
| chilmesh-python | P7 | 2.4 ± 6.4 | 1.182 ± 0.016 | 0.9991 | 0.986 |
| chilmesh-python | data_ready | -56.3 ± 24.1 | 6.970 ± 0.061 | 0.9996 | 1.061 |
| chilmesh-python | query_ready | -55.2 ± 31.6 | 8.127 ± 0.080 | 0.9995 | 0.887 |
| chilmesh-legacy | P1 | -12.8 ± 28.8 | 8.833 ± 0.073 | 0.9997 | 1.062 |
| chilmesh-legacy | P2 | 0.0 ± 0.0 | 0.000 ± 0.000 | 0.3818 | 0.216 |
| chilmesh-legacy | P3 | -0.6 ± 0.5 | 0.040 ± 0.001 | 0.9956 | 0.993 |
| chilmesh-legacy | P4 | 0.1 ± 0.0 | 0.000 ± 0.000 | 0.9160 | 0.334 |
| chilmesh-legacy | data_ready | -13.4 ± 28.6 | 8.873 ± 0.072 | 0.9997 | 1.061 |

Adjacency C++ vs Python Edge2Vert hash: {'uniform_1k': 'equal', 'uniform_3k': 'equal', 'uniform_10k': 'equal', 'uniform_50k': 'equal', 'uniform_100k': 'equal', 'uniform_273k': 'equal', 'uniform_1m': 'equal', 'bseg2_3k': 'equal', 'bseg16_3k': 'equal', 'bseg64_3k': 'equal'}
