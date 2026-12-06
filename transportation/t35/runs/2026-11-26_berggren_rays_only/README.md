# T(3,5): Berggren's triangulation (cubic excess 11,949) → the height search alone → 0; seed 1, k = 120, 2026-11-25/26

`transportation/t35/repro_run.py --seed 1 --workers 8 --escape 120` (rounds of 8,000 iterations per worker,
`--clock iters`, `QT_DETERMINISTIC=1`; recentering at or below cubic excess 150): 59 rounds, 18.9 h on an 8-core
laptop; Algorithm 3.11 was never called. The run repeats exactly on the same machine and package versions
(`ENV.json`). The problem file is `../2026-11-22_berggren_alternation/problem.json`.

| file | |
|---|---|
| `F.8D.196523.quadratic_triangulation.json.gz` | the quadratic triangulation (sha256 of the uncompressed file a2d1eeca…): 5,128,095 unimodular maximal cliques, least slack in (3.3) 58,024,722,432 |
| `check.json` | `src/height_search/check.py --no-3P`: cubic excess 0, no ties, no cubic fiber without a standard monomial |
| `RaysOnly_seed1_escape120_SCORE0000.candidate.json.gz` | the state of cubic excess 0 |
| `ROUTE.jsonl`, `ROUTE.md`, `LOG`, `ENV.json` | the route with its statistics, the log, the environment |
