# T(3,5): Berggren's triangulation (cubic excess 11,949) → the height search and Algorithm 3.11 in turn → 0, 2026-11-20/22

Route: 11,949 —height search→ 80 —Algorithm 3.11→ 54 —height search with recentering→ 38 —Algorithm 3.11→ 17
—height search with recentering→ 5 —no auxiliary graph; step P3 of Algorithm 3.11, with one more ring of fibers
released (15 dependences)→ 0 (Section 4.4 of the paper). The start is the edge graph of Berggren's triangulation
with the recorded source priority (`transportation/berggren.py 5`). The run used wall-clock limits and a shared pool,
so it cannot be regenerated; `ROUTE.json` records every state (cubic excess, method, SHA-256) and
`transportation/t35/verify_route.py .` rechecks them (`ROUTE.verified.json`: 46 of 46 pass).

| file | |
|---|---|
| `F.8D.196523.quadratic_triangulation.json.gz` | the quadratic triangulation (sha256 of the uncompressed file a646a896…): 5,128,095 unimodular maximal cliques, least slack in (3.3) 3; its heights are those of the certificate in `certificates/dim8/exceptional` |
| `BerggrenRerun_SCORE0080 / 0005 / 0000.candidate.json.gz` | three states of the route |
| `ROUTE.json`, `ROUTE.md`, `ROUTE.verified.json` | the record of the route and its recheck |
| `problem.json` | the problem file (`transportation/t35/make_problem.py`) |
| `route/` | all 46 states (31 MB) |
