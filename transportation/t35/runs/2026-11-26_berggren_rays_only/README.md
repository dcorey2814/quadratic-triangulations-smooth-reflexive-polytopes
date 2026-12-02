# Berggren's framing triangulation (excess 11,949) -> height search alone (rays, LP re-centring at or below 150), deterministic run, seed 1, escape allowance 120, 2026-11-25/26

`src/t35/repro_run.py --seed 1 --workers 8` (rounds of 8,000 iterations per worker, `--clock iters`,
`QT_DETERMINISTIC=1`): 59 rounds, 18.9 h on an 8-core laptop; the pair search was never called.  The run is
exactly repeatable on the same machine and package versions (`ENV.json`).  The problem file is
`../2026-11-22_berggren_alternation/problem.json`.

| file | |
|---|---|
| `F.8D.196523.quadratic_triangulation.json.gz` | the certificate (sha256 of the uncompressed file a2d1eeca…); Julia `verify_direct`: PASSED, 5,128,095 unimodular maximal cliques, minimum slack 58,024,722,432 |
| `check.json` | `src/height_space_search/check.py --no-3P`: YES (no ties, excess 0, missing 0) |
| `RaysOnly_seed1_escape120_SCORE0000.candidate.json.gz` | the score-0 state |
| `ROUTE.jsonl`, `ROUTE.md`, `LOG`, `ENV.json` | the route with its statistics, the log, the environment |
