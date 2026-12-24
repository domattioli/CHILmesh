# Container full run (2026-12-24)

Same 4-vCPU shared container as `container-smoke`, default protocol: 3% sentinel drift
limit, 2 immediate retries, 7 blocks (1 warm-up, first 5 accepted of blocks 1-6).
584 attempts: 315 ok, 248 dropped for drift, 21 failed (chilmesh on irregular_100k).
8 cells are short (4 of 5 accepted). 52 of 55 cells have a phase with IQR/median over 3%.
Not publishable; the 16-core Codespace (#310) and Vast runs remain the reference.
