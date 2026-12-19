# Container smoke run (2026-12-19)

4-vCPU shared cloud container, Python 3.11, chilmesh 1.7.0 (C++ backend 0.6.0),
adcircpy 1.2.7 with pandas 2.3.3. Not a publishable campaign:

- The sentinel baseline moved between distinct levels (1.26-2.7 ms) during the run, so
  the drift limit was relaxed to 10% with 2 immediate retries (default: 3%).
  Even then 353 of 676 attempts were dropped for drift, and every cell has
  IQR/median over 3%.
- Fixtures were staged on tmpfs; the campaign manifest records the paths.

`stage0.md` was run by the wrapper before the campaign; `stage0-replicate.md` is an
earlier standalone run.
