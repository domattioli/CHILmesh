# Stage 0: adcircpy open() probe

Versions: {'adcircpy': '1.2.7', 'pandas': '2.3.3', 'pyproj': '3.7.2', 'numpy': '2.4.6'}; pinned core 3; import adcircpy 1968.5 ms (before any timer).

## E1 first vs later open() in one process (ms; 3 processes each)

| mesh / crs | open 1 | opens 2-6 median | per-process opens |
|---|---:|---:|---|
| uniform_10k|none | 1553.2 | 1383.8 | 1906.9,1851.6,1867.4,1875.7,1923.5,1846.3; 1553.2,1383.8,1327.8,1432.8,1515.0,1257.4; 1334.3,1276.8,1245.4,1202.1,1244.6,1204.2 |
| uniform_100k|none | 1620.8 | 1432.4 | 1470.8,1547.7,1653.1,1358.7,1504.7,1651.1; 1625.4,1784.3,1879.3,1382.3,1404.5,1401.5; 1620.8,1408.0,1432.4,1410.8,1392.0,1516.5 |
| uniform_10k|false | 28.1 | 24.9 | 28.1,24.8,31.8,27.0,24.9,27.5; 28.1,24.9,25.3,25.1,24.0,26.5; 27.7,25.3,24.3,24.5,24.2,24.9 |
| uniform_100k|false | 295.7 | 288.5 | 211.6,195.1,205.7,195.2,194.8,193.6; 312.5,302.3,304.2,305.8,305.8,310.4; 295.7,283.5,288.5,298.4,304.1,274.9 |

## E2 fresh process (1 open each) vs warm (E1 opens 2-6), ms

| mesh / crs | fresh median | fresh all | warm median |
|---|---:|---|---:|
| uniform_100k|none | 1736.4 | 2124.0, 1449.0, 1420.7, 1739.1, 1736.4 | 1432.4 |
| uniform_100k|false | 267.5 | 316.4, 210.6, 211.6, 267.5, 279.5 | 288.5 |

## E3 rotated mesh order (crs=None), open ms (CRS-probe ms)

- rotation 0: uniform_1k.14 1362.0 (1351.3) → uniform_10k.14 1257.0 (1221.9) → uniform_100k.14 1621.6 (1307.4)
- rotation 1: uniform_10k.14 1753.8 (1713.8) → uniform_100k.14 1705.1 (1459.9) → uniform_1k.14 1413.8 (1402.7)
- rotation 2: uniform_100k.14 1715.7 (1442.5) → uniform_1k.14 1358.3 (1351.5) → uniform_10k.14 1441.5 (1417.4)

## E4 cProfile (uniform_100k, crs=None), top 15 by cumulative time

### open0

```
         613691 function calls (613115 primitive calls) in 2.052 seconds
   Ordered by: cumulative time
   List reduced from 668 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    2.052    2.052 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    2.041    2.041 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    1.698    0.425 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    1.698    0.425 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    1.698    0.424    1.698    0.424 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.012    0.012    0.341    0.341 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.180    0.090 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.000    0.000    0.179    0.090 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.175    0.087 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.154    0.077    0.163    0.081 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
       30    0.039    0.001    0.148    0.005 {method 'join' of 'str' objects}
   198451    0.044    0.000    0.069    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.039    0.000    0.042    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.023    0.000    0.040    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.012    0.003 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

### open2

```
         612678 function calls (612542 primitive calls) in 2.189 seconds
   Ordered by: cumulative time
   List reduced from 606 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    2.189    2.189 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    2.179    2.179 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    1.668    0.417 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    1.668    0.417 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    1.667    0.417    1.668    0.417 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.017    0.017    0.510    0.510 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.267    0.134 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.001    0.000    0.267    0.133 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.261    0.131 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.236    0.118    0.248    0.124 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
        5    0.055    0.011    0.222    0.044 {method 'join' of 'str' objects}
   198451    0.079    0.000    0.127    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.062    0.000    0.065    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.024    0.000    0.040    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.013    0.003 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

## E5 forced materialisation (uniform_273k), ms

| crs | open | open ms | materialise | re-materialise | CRS probe |
|---|---:|---:|---:|---:|---:|
| None | 1 | 2375.9 | 79.0 | 64.3 | 1518.7 |
| None | 2 | 2333.2 | 86.6 | 82.9 | 1674.3 |
| None | 3 | 2417.4 | 78.4 | 77.4 | 1673.1 |
| False | 1 | 781.5 | 91.9 | 85.9 | — |
| False | 2 | 763.3 | 90.8 | 87.0 | — |
| False | 3 | 732.9 | 82.8 | 72.5 | — |

## E6 syscalls inside one open() (strace window between markers)

| mesh / crs | open | syscalls | read() bytes | files opened | top syscalls |
|---|---:|---:|---:|---:|---|
| uniform_10k|none | first | 14651 | 52944257 | 10 | pread64 12733, pwrite64 1684, read 108, brk 31, fstat 25, access 16 |
| uniform_10k|none | second | 14605 | 52759893 | 9 | pread64 12688, pwrite64 1684, read 107, brk 41, fstat 25, access 16 |
| uniform_100k|none | first | 15809 | 61723221 | 10 | pread64 12733, pwrite64 1684, read 1180, brk 41, mmap 33, munmap 30 |
| uniform_100k|none | second | 15736 | 61538857 | 9 | pread64 12688, pwrite64 1684, read 1179, mmap 30, brk 29, munmap 28 |
| uniform_10k|false | first | 149 | 871813 | 1 | read 107, brk 31, newfstatat 5, openat 1, fstat 1, ioctl 1 |
| uniform_10k|false | second | 114 | 871813 | 1 | read 107, brk 2, openat 1, fstat 1, ioctl 1, lseek 1 |
| uniform_100k|false | first | 1307 | 9650777 | 1 | read 1179, brk 41, mmap 33, munmap 30, mremap 11, newfstatat 5 |
| uniform_100k|false | second | 1286 | 9650777 | 1 | read 1179, mmap 32, munmap 30, brk 26, mremap 11, madvise 3 |

Files opened during the first crs=None open (sample): ['"/dev/shm/chilmesh-phase/uniform_10k.14"', '"/dev/urandom"', '"/tmp/etilqs_af455c985c1c5aed"', '"/tmp/etilqs_8d2b6652d55d31cb"', '"/tmp/etilqs_15545ec7df1c3c7"', '"/tmp/etilqs_ef9849945ce81eaf"', '"/tmp/etilqs_12a3c22e31f128b0"', '"/tmp/etilqs_fefd95280952d147"', '"/tmp/etilqs_fca28b5568b186c6"', '"/tmp/etilqs_d8a59e2b39275414"']

/proc/self/io per open (uniform_100k):

- crs=none open 1: rchar 61723321, syscr 13915, read_bytes 0, minflt 11037, majflt 0
- crs=none open 2: rchar 61538980, syscr 13869, read_bytes 0, minflt 7276, majflt 0
- crs=false open 1: rchar 9650877, syscr 1181, read_bytes 0, minflt 10911, majflt 0
- crs=false open 2: rchar 9650877, syscr 1181, read_bytes 0, minflt 7491, majflt 0

## E7 title-line tokens (uniform_10k, 3 opens each), ms

| title tokens | crs=None opens | CRS calls (ms each, open 1) | crs=False opens |
|---|---|---|---|
| 0 | 41.7, 37.9, 40.9 | — | 30.7, 31.3, 29.3 |
| 1 | 354.5, 317.5, 325.3 | 321.7 | 31.3, 27.1, 26.6 |
| 2 | 338.8, 353.8, 355.4 | 284.9, 25.9 | 37.2, 34.4, 31.5 |
| 4 | 942.7, 998.9, 1012.9 | 294.9, 26.7, 287.3, 302.3 | 28.8, 29.1, 28.4 |
| 8 | 1936.0, 2548.8, 2446.3 | 423.6, 27.3, 330.0, 321.2, 339.4, 33.0, 24.9, 390.2 | 35.6, 32.4, 30.7 |
| epsg-first | 46.8, 35.1, 36.6 | 5.6 | 39.2, 34.6, 35.8 |
