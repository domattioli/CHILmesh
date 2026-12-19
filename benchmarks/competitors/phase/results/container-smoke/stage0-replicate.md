# Stage 0: adcircpy open() probe

Versions: {'adcircpy': '1.2.7', 'pandas': '2.3.3', 'pyproj': '3.7.2', 'numpy': '2.4.6'}; pinned core 3; import adcircpy 1778.0 ms (before any timer).

## E1 first vs later open() in one process (ms; 3 processes each)

| mesh / crs | open 1 | opens 2-6 median | per-process opens |
|---|---:|---:|---|
| uniform_10k|none | 1030.2 | 938.3 | 1030.2,1119.4,938.3,1144.0,1038.4,821.8; 1152.4,1012.0,1112.7,1227.3,727.5,704.3; 844.2,842.0,1166.6,796.6,858.3,872.1 |
| uniform_100k|none | 1041.0 | 1375.9 | 1041.0,1315.7,1440.3,1375.9,1463.7,1447.6; 1467.5,1434.2,1448.3,1457.9,1452.0,964.2; 1003.7,997.4,982.6,980.8,984.4,1012.4 |
| uniform_10k|false | 25.0 | 18.2 | 23.8,18.2,16.3,16.6,18.3,16.7; 27.3,20.8,19.1,17.8,19.4,18.9; 25.0,20.2,23.3,17.7,17.8,17.1 |
| uniform_100k|false | 258.7 | 224.4 | 258.7,266.3,258.5,224.4,208.0,199.8; 290.3,254.3,249.9,251.9,254.3,239.2; 191.2,183.3,186.8,211.7,197.8,193.1 |

## E2 fresh process (1 open each) vs warm (E1 opens 2-6), ms

| mesh / crs | fresh median | fresh all | warm median |
|---|---:|---|---:|
| uniform_100k|none | 1242.5 | 1306.0, 1327.5, 1139.2, 1242.5, 1119.8 | 1375.9 |
| uniform_100k|false | 262.2 | 252.5, 262.2, 267.6, 272.3, 221.0 | 224.4 |

## E3 rotated mesh order (crs=None), open ms (CRS-probe ms)

- rotation 0: uniform_1k.14 1174.8 (1158.6) → uniform_10k.14 1192.2 (1160.0) → uniform_100k.14 1088.6 (869.6)
- rotation 1: uniform_10k.14 844.2 (815.8) → uniform_100k.14 991.6 (788.4) → uniform_1k.14 885.2 (876.5)
- rotation 2: uniform_100k.14 879.5 (699.1) → uniform_1k.14 713.4 (705.7) → uniform_10k.14 672.8 (653.4)

## E4 cProfile (uniform_100k, crs=None), top 15 by cumulative time

### open0

```
         613693 function calls (613117 primitive calls) in 0.986 seconds
   Ordered by: cumulative time
   List reduced from 668 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    0.986    0.986 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    0.978    0.978 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    0.685    0.171 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    0.685    0.171 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    0.684    0.171    0.684    0.171 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.016    0.016    0.293    0.293 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.153    0.076 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.000    0.000    0.152    0.076 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.148    0.074 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.131    0.066    0.139    0.069 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
       30    0.034    0.001    0.122    0.004 {method 'join' of 'str' objects}
   198451    0.034    0.000    0.057    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.036    0.000    0.037    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.017    0.000    0.031    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.009    0.002 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

### open2

```
         612680 function calls (612544 primitive calls) in 0.921 seconds
   Ordered by: cumulative time
   List reduced from 606 to 15 due to restriction <15>
   ncalls  tottime  percall  cumtime  percall filename:lineno(function)
        1    0.000    0.000    0.921    0.921 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/fort14.py:214(open)
        1    0.000    0.000    0.914    0.914 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:253(read)
        4    0.000    0.000    0.664    0.166 /home/user/CHILmesh/benchmarks/competitors/adapters/adcircpy_stage0.py:91(from_user_input)
        4    0.000    0.000    0.664    0.166 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:477(from_user_input)
        4    0.664    0.166    0.664    0.166 /opt/phase/adcircpy/lib/python3.11/site-packages/pyproj/crs/crs.py:185(__init__)
        1    0.014    0.014    0.249    0.249 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:14(read_fort14)
        2    0.000    0.000    0.130    0.065 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:868(read_csv)
        2    0.000    0.000    0.130    0.065 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:583(_read)
        2    0.000    0.000    0.127    0.063 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/readers.py:1907(read)
        2    0.110    0.055    0.118    0.059 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/io/parsers/c_parser_wrapper.py:222(read)
        5    0.027    0.005    0.104    0.021 {method 'join' of 'str' objects}
   198451    0.031    0.000    0.051    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:35(<genexpr>)
   299580    0.030    0.000    0.032    0.000 {method 'readline' of '_io.TextIOWrapper' objects}
    99857    0.014    0.000    0.026    0.000 /opt/phase/adcircpy/lib/python3.11/site-packages/adcircpy/mesh/parsers/grd.py:21(<genexpr>)
        4    0.000    0.000    0.009    0.002 /opt/phase/adcircpy/lib/python3.11/site-packages/pandas/core/frame.py:698(__init__)
```

## E5 forced materialisation (uniform_273k), ms

| crs | open | open ms | materialise | re-materialise | CRS probe |
|---|---:|---:|---:|---:|---:|
| None | 1 | 1658.2 | 91.3 | 89.7 | 1088.6 |
| None | 2 | 1561.5 | 73.8 | 72.0 | 935.8 |
| None | 3 | 1851.4 | 88.2 | 78.2 | 1169.9 |
| False | 1 | 685.4 | 83.4 | 85.5 | — |
| False | 2 | 501.0 | 65.0 | 58.9 | — |
| False | 3 | 509.9 | 65.4 | 61.2 | — |

## E6 syscalls inside one open() (strace window between markers)

| mesh / crs | open | syscalls | read() bytes | files opened | top syscalls |
|---|---:|---:|---:|---:|---|
| uniform_10k|none | first | 14651 | 52944257 | 10 | pread64 12733, pwrite64 1684, read 108, brk 31, fstat 25, access 16 |
| uniform_10k|none | second | 14605 | 52759893 | 9 | pread64 12688, pwrite64 1684, read 107, brk 41, fstat 25, access 16 |
| uniform_100k|none | first | 15809 | 61723221 | 10 | pread64 12733, pwrite64 1684, read 1180, brk 41, mmap 33, munmap 30 |
| uniform_100k|none | second | 15735 | 61538857 | 9 | pread64 12688, pwrite64 1684, read 1179, mmap 30, munmap 28, brk 28 |
| uniform_10k|false | first | 151 | 871813 | 1 | read 107, brk 31, newfstatat 5, mmap 2, openat 1, fstat 1 |
| uniform_10k|false | second | 117 | 871813 | 1 | read 107, brk 3, openat 1, fstat 1, ioctl 1, lseek 1 |
| uniform_100k|false | first | 1307 | 9650777 | 1 | read 1179, brk 41, mmap 33, munmap 30, mremap 11, newfstatat 5 |
| uniform_100k|false | second | 1288 | 9650777 | 1 | read 1179, mmap 33, munmap 31, brk 26, mremap 11, madvise 3 |

Files opened during the first crs=None open (sample): ['"/dev/shm/phase/fx/uniform_10k.14"', '"/dev/urandom"', '"/tmp/etilqs_9a151effa4855ba1"', '"/tmp/etilqs_9aba5c4518604610"', '"/tmp/etilqs_ca81b41e9b2949fd"', '"/tmp/etilqs_b07a31bc7150919"', '"/tmp/etilqs_2df06d707182e3d3"', '"/tmp/etilqs_60432b0227472000"', '"/tmp/etilqs_9d69540d281dc9b6"', '"/tmp/etilqs_3763bcf7c9eeaf9f"']

/proc/self/io per open (uniform_100k):

- crs=none open 1: rchar 61723321, syscr 13915, read_bytes 0, minflt 33692, majflt 0
- crs=none open 2: rchar 61538980, syscr 13869, read_bytes 0, minflt 27294, majflt 0
- crs=false open 1: rchar 9650877, syscr 1181, read_bytes 0, minflt 33295, majflt 0
- crs=false open 2: rchar 9650877, syscr 1181, read_bytes 0, minflt 27702, majflt 0

## E7 title-line tokens (uniform_10k, 3 opens each), ms

| title tokens | crs=None opens | CRS calls (ms each, open 1) | crs=False opens |
|---|---|---|---|
| 0 | 35.2, 28.0, 29.4 | — | 33.8, 27.1, 28.4 |
| 1 | 352.0, 349.6, 341.4 | 315.4 | 33.6, 28.4, 28.8 |
| 2 | 229.5, 240.8, 248.3 | 185.4, 19.9 | 34.4, 29.8, 29.6 |
| 4 | 807.0, 900.4, 926.6 | 298.9, 21.8, 246.5, 205.3 | 32.5, 27.6, 27.1 |
| 8 | 1559.9, 1622.8, 1438.2 | 288.8, 23.4, 291.4, 289.9, 292.6, 25.2, 24.3, 292.0 | 32.3, 25.7, 26.9 |
| epsg-first | 26.8, 20.2, 19.5 | 2.5 | 26.2, 23.3, 22.0 |
