# Berggren's framing triangulation (excess 11,949) -> height search and alternating pair search in turn -> joint repair 5 -> 0, 2026-11-20/22

Route: 11,949 —rays→ 80 —Algorithm 3.10→ 54 —rays + LP→ 38 —Algorithm 3.10→ 17 —rays + LP→ 5 —joint repair
(Algorithm 3.9 with one more ring of fibres released, 15 dependences)→ 0.  The only input was Berggren's
triangulation with the recorded source priority (`src/t35/framing.py`).  The run used wall-clock limits and a
shared pool, so it cannot be regenerated; `ROUTE.json` records every state (excess, method, command, SHA-256)
and `src/t35/verify_route.py .` rechecks them (`ROUTE.verified.json`: 46 of 46 pass).

| file | |
|---|---|
| `F.8D.196523.quadratic_triangulation.json.gz` | the certificate (sha256 of the uncompressed file a646a896…); Julia `verify_direct`: PASSED, 5,128,095 unimodular maximal cliques, minimum slack 3 |
| `BerggrenRerun_SCORE0080 / 0005 / 0000.candidate.json.gz` | three states of the route |
| `ROUTE.json`, `ROUTE.md`, `ROUTE.verified.json` | the ledger of the route and its recheck |
| `problem.json` | the problem file (`src/t35/make_problem.py`) |
| `route/` | all 46 states (31 MB) |
