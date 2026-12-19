# Stage 0: adcircpy open() probe

Versions: {'adcircpy': '1.2.7', 'pandas': '2.3.3', 'pyproj': '3.7.2', 'numpy': '2.4.6'}; pinned core 3; import adcircpy 1149.6 ms (before any timer).

## E1 first vs later open() in one process (ms; 3 processes each)

| mesh / crs | open 1 | opens 2-6 median | per-process opens |
|---|---:|---:|---|
| uniform_10k|none | 1189.8 | 957.4 | 1189.8,957.4,1121.2,1188.9,1050.4,867.6; 1305.2,1320.2,1137.9,1024.2,730.6,963.5; 927.0,876.2,863.4,854.6,909.4,828.8 |
| uniform_100k|none | 1551.6 | 1315.0 | 1105.1,1514.0,1315.0,1162.7,1303.5,1286.8; 1579.4,1596.9,1560.2,1458.8,1225.7,1304.6; 1551.6,1396.2,1481.0,1237.4,1239.8,1432.9 |
| uniform_10k|false | 25.0 | 21.7 | 36.4,30.2,27.3,35.0,30.7,34.2; 22.3,19.3,20.1,20.3,19.0,17.9; 25.0,20.4,23.6,21.7,23.2,21.6 |
| uniform_100k|false | 243.6 | 225.1 | 243.6,244.0,264.5,270.8,245.9,230.3; 249.0,227.7,222.8,233.4,218.5,224.3; 227.8,218.7,225.0,225.1,218.2,215.1 |

## E2 fresh process (1 open each) vs warm (E1 opens 2-6), ms

| mesh / crs | fresh median | fresh all | warm median |
|---|---:|---|---:|
| uniform_100k|none | 1102.1 | 1155.0, 1102.1, 1042.8, 1109.4, 1080.1 | 1315.0 |
| uniform_100k|false | 257.9 | 231.7, 237.6, 257.9, 294.5, 264.8 | 225.1 |

## E3 rotated mesh order (crs=None), open ms (CRS-probe ms)

- rotation 0: uniform_1k.14 1190.7 (1178.9) → uniform_10k.14 1125.3 (1097.5) → uniform_100k.14 1508.7 (1220.7)
- rotation 1: uniform_10k.14 1247.8 (1212.0) → uniform_100k.14 1504.6 (1232.4) → uniform_1k.14 866.1 (857.6)
- rotation 2: uniform_100k.14 1068.5 (817.9) → uniform_1k.14 800.5 (792.7) → uniform_10k.14 873.7 (851.5)

## E4 cProfile (uniform_100k, crs=None), top 15 by cumulative time

### open0

```
         613691 function calls (613115 primitive calls) in 1.171 seconds
   Ordered by: cumulative time
   List reduced from 668 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    1.171    1.171 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    1.162    1.162 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    0.873    0.218 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    0.873    0.218 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    0.872    0.218    0.873    0.218 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.017    0.017    0.289    0.289 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.149    0.075 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.000    0.000    0.149    0.074 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.144    0.072 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.126    0.063    0.134    0.067 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
       30    0.035    0.001    0.120    0.004 {method 'join' of 'str' objects}
   198451    0.036    0.000    0.060    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.034    0.000    0.036    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.014    0.000    0.025    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.010    0.002 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

### open2

```
         612678 function calls (612542 primitive calls) in 0.949 seconds
   Ordered by: cumulative time
   List reduced from 606 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    0.949    0.949 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    0.943    0.943 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    0.644    0.161 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    0.644    0.161 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    0.644    0.161    0.644    0.161 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.017    0.017    0.298    0.298 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.154    0.077 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.000    0.000    0.154    0.077 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.151    0.075 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.132    0.066    0.141    0.070 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
        5    0.034    0.007    0.124    0.025 {method 'join' of 'str' objects}
   198451    0.037    0.000    0.062    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.036    0.000    0.038    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.016    0.000    0.029    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.010    0.002 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

## E5 forced materialisation (uniform_273k), ms

| crs | open | open ms | materialise | re-materialise | CRS probe |
|---|---:|---:|---:|---:|---:|
| None | 1 | 1282.3 | 72.8 | 67.0 | 741.7 |
| None | 2 | 1423.0 | 84.5 | 87.0 | 849.2 |
| None | 3 | 1919.6 | 110.9 | 95.2 | 1231.8 |
| False | 1 | 515.2 | 67.7 | 69.4 | — |
| False | 2 | 527.1 | 64.9 | 61.7 | — |
| False | 3 | 545.5 | 65.9 | 71.5 | — |

## E6 syscalls inside one open() (strace window between markers)

| mesh / crs | open | syscalls | read() bytes | files opened | top syscalls |
|---|---:|---:|---:|---:|---|
| uniform_10k|none | first | 14651 | 52944257 | 10 | pread64 12733, pwrite64 1684, read 108, brk 31, fstat 25, access 16 |
| uniform_10k|none | second | 14605 | 52759893 | 9 | pread64 12688, pwrite64 1684, read 107, brk 41, fstat 25, access 16 |
| uniform_100k|none | first | 15809 | 61723221 | 10 | pread64 12733, pwrite64 1684, read 1180, brk 41, mmap 33, munmap 30 |
| uniform_100k|none | second | 15736 | 61538857 | 9 | pread64 12688, pwrite64 1684, read 1179, mmap 31, munmap 29, brk 27 |
| uniform_10k|false | first | 149 | 871813 | 1 | read 107, brk 31, newfstatat 5, openat 1, fstat 1, ioctl 1 |
| uniform_10k|false | second | 114 | 871813 | 1 | read 107, brk 2, openat 1, fstat 1, ioctl 1, lseek 1 |
| uniform_100k|false | first | 1307 | 9650777 | 1 | read 1179, brk 41, mmap 33, munmap 30, mremap 11, newfstatat 5 |
| uniform_100k|false | second | 1288 | 9650777 | 1 | read 1179, mmap 33, munmap 31, brk 26, mremap 11, madvise 3 |

Files opened during the first crs=None open (sample): ['"/dev/shm/chilmesh-phase/uniform_10k.14"', '"/dev/urandom"', '"/tmp/etilqs_e8141b9b051c52ce"', '"/tmp/etilqs_e6b4a694394eaeb6"', '"/tmp/etilqs_a23200e9758e614e"', '"/tmp/etilqs_85b00ab48fc141f8"', '"/tmp/etilqs_832f5c7cc1e3e69a"', '"/tmp/etilqs_f500f4e5ee730a34"', '"/tmp/etilqs_a79636497fb31a5b"', '"/tmp/etilqs_75c56d8fb1448bcd"']

/proc/self/io per open (uniform_100k):

- crs=none open 1: rchar 61723321, syscr 13915, read_bytes 0, minflt 34203, majflt 0
- crs=none open 2: rchar 61538980, syscr 13869, read_bytes 0, minflt 27326, majflt 0
- crs=false open 1: rchar 9650877, syscr 1181, read_bytes 0, minflt 33806, majflt 0
- crs=false open 2: rchar 9650877, syscr 1181, read_bytes 0, minflt 27702, majflt 0

## E7 title-line tokens (uniform_10k, 3 opens each), ms

| title tokens | crs=None opens | CRS calls (ms each, open 1) | crs=False opens |
|---|---|---|---|
| 0 | 25.0, 20.1, 21.8 | — | 37.3, 31.2, 31.4 |
| 1 | 268.2, 290.6, 273.6 | 239.4 | 45.6, 37.6, 38.1 |
| 2 | 387.5, 367.8, 363.3 | 321.0, 25.1 | 35.0, 31.0, 30.0 |
| 4 | 984.1, 659.0, 659.0 | 308.1, 25.0, 307.2, 307.1 | 26.4, 21.3, 23.3 |
| 8 | 1215.6, 1186.3, 1551.4 | 292.6, 17.9, 206.5, 205.3, 209.3, 18.1, 16.4, 212.5 | 32.8, 27.4, 28.8 |
| epsg-first | 34.6, 24.5, 24.6 | 1.7 | 23.1, 18.7, 20.3 |
