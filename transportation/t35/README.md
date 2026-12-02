# transportation/t35 — T(3,5) = F.8D.196523 (paper, Section 4.4; docs/T35.md)

| file | |
|---|---|
| `make_problem.py` | the problem file of T(3,5) for src/height_search and src/search_on_pairs (3,391 points, no hyperplanes) |
| `repro_run.py` | the driver of the November runs: rounds of Algorithm 3.8 on several workers with LP recentering at low excess, Algorithm 3.11 (`search_on_pairs pairs`) when the height search stalls, a further SAT search at the end; every time limit is a count, so a run repeats exactly |
| `alternate.py` | the earlier driver with wall-clock limits (the hand-chained run of 2026-11-20/22) |
| `bench.py` | shared helpers of the two drivers (environment, pools of states, runs of the methods) |
| `route_report.py`, `verify_route.py` | the statistics of a run (ROUTE.md) and an exact recheck of every state of a route |
| `export_certificate.py` | a score-0 candidate as a materialized triangulation in tables, read by Julia `t35_direct_certificate` |
| `berggren.py` (in ../) | Berggren's graph (cubic excess 11,949), the start of every run |
| `setup_python.sh` | a virtual environment `.venv-t35` with NumPy, SciPy, highspy and python-sat |

```bash
transportation/t35/setup_python.sh
.venv-t35/bin/python3 transportation/t35/repro_run.py --out runs/t35 --seed 1 --workers 8 --escape 120 --max-idle-cycles 6
```

The run of seed 1 took 59 rounds and 19 hours on an eight-core laptop and reached excess 0 without the search on
pairs (transportation/t35/runs/2026-11-26_berggren_rays_only).  The starting height of Berggren's graph is computed by
`search_on_pairs realize`; the recorded runs used the same computation in the first version of that package.

`runs/` holds the records of the two runs whose certificates were checked: `2026-11-22_berggren_alternation/` (the
height search and the search on pairs in alternation; its heights are those of `certificates/dim8/exceptional`) and
`2026-11-26_berggren_rays_only/` (the height search alone).
