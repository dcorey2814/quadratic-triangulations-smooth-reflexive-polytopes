# The recorded route from Berggren's triangulation to a quadratic triangulation of T(3,5) (2026-11-20 to 22)

46 states, each with an exact integer height; every one rechecked by `test/t35_methods/verify_route.py`: **all pass**.
The searches that produced them were limited by wall-clock time and cannot be regenerated exactly; this ledger is the record.

| # | excess | duplicated cubic fibres | fibres changed | cubic fibres changed | how it was reached | file |
|---:|---:|---:|---:|---:|---|---|
| 0 | 11,949 | 11,945 | | | start: Berggren's framing triangulation with a realizing height | `route/000_SCORE11949.candidate.json.gz` |
| 1 | 2,452 | 2,452 | 11,737 | 357,978 | rays, pipeline with shared pool (8 workers, 2.6 h) | `route/001_SCORE02452.candidate.json.gz` |
| 2 | 1,774 | 1,774 | 7,915 | 273,422 | rays, pipeline with shared pool and region phases (8 workers, 11.6 h) | `route/002_SCORE01774.candidate.json.gz` |
| 3 | 1,670 | 1,670 | 2,946 | 107,791 | plain rays, 8 independent workers, 30-min round 1 | `route/003_SCORE01670.candidate.json.gz` |
| 4 | 1,354 | 1,354 | 3,498 | 130,416 | plain rays, 8 independent workers, 30-min round 2 | `route/004_SCORE01354.candidate.json.gz` |
| 5 | 979 | 979 | 3,671 | 137,131 | plain rays, 8 independent workers, 30-min round 3 | `route/005_SCORE00979.candidate.json.gz` |
| 6 | 892 | 892 | 2,662 | 99,152 | plain rays, 8 independent workers, 30-min round 4 | `route/006_SCORE00892.candidate.json.gz` |
| 7 | 646 | 646 | 3,359 | 127,000 | plain rays, 8 independent workers, 30-min round 5 | `route/007_SCORE00646.candidate.json.gz` |
| 8 | 576 | 576 | 2,849 | 105,802 | plain rays, 8 independent workers, 30-min round 6 | `route/008_SCORE00576.candidate.json.gz` |
| 9 | 471 | 471 | 2,684 | 96,324 | plain rays, 8 independent workers, 30-min round 7 | `route/009_SCORE00471.candidate.json.gz` |
| 10 | 397 | 397 | 2,616 | 95,456 | plain rays, 8 independent workers, 30-min round 8 | `route/010_SCORE00397.candidate.json.gz` |
| 11 | 342 | 342 | 2,666 | 97,039 | plain rays, 8 independent workers, 30-min round 9 | `route/011_SCORE00342.candidate.json.gz` |
| 12 | 210 | 210 | 3,054 | 112,559 | plain rays, 8 independent workers, 30-min round 10 | `route/012_SCORE00210.candidate.json.gz` |
| 13 | 188 | 188 | 2,019 | 76,888 | plain rays, 8 independent workers, 30-min round 11 | `route/013_SCORE00188.candidate.json.gz` |
| 14 | 160 | 160 | 2,183 | 79,246 | plain rays, 8 independent workers, 30-min round 12 | `route/014_SCORE00160.candidate.json.gz` |
| 15 | 141 | 141 | 2,123 | 77,785 | plain rays, 8 independent workers, 30-min round 13 | `route/015_SCORE00141.candidate.json.gz` |
| 16 | 130 | 130 | 1,933 | 70,573 | plain rays, 8 independent workers, 30-min round 14 | `route/016_SCORE00130.candidate.json.gz` |
| 17 | 115 | 115 | 2,103 | 78,103 | plain rays, 8 independent workers, 30-min round 15 | `route/017_SCORE00115.candidate.json.gz` |
| 18 | 112 | 112 | 1,497 | 54,308 | plain rays, 8 independent workers, 30-min round 16 | `route/018_SCORE00112.candidate.json.gz` |
| 19 | 97 | 97 | 1,844 | 67,454 | plain rays, 8 independent workers, 30-min round 17 | `route/019_SCORE00097.candidate.json.gz` |
| 20 | 80 | 80 | 1,958 | 71,329 | plain rays, 8 independent workers, 30-min round 18 | `route/020_SCORE00080.candidate.json.gz` |
| 21 | 78 | 78 | 9 | 260 | Algorithm 3.10 (auxiliary graph from G_h) | `route/021_SCORE00078.candidate.json.gz` |
| 22 | 76 | 76 | 24 | 714 | Algorithm 3.10 (auxiliary graph from G_h) | `route/022_SCORE00076.candidate.json.gz` |
| 23 | 73 | 73 | 3 | 63 | Algorithm 3.10 (auxiliary graph from G_h) | `route/023_SCORE00073.candidate.json.gz` |
| 24 | 72 | 72 | 1 | 16 | Algorithm 3.10 (auxiliary graph from G_h) | `route/024_SCORE00072.candidate.json.gz` |
| 25 | 68 | 68 | 6 | 184 | Algorithm 3.10 (auxiliary graph from G_h) | `route/025_SCORE00068.candidate.json.gz` |
| 26 | 67 | 67 | 1 | 24 | Algorithm 3.10 (auxiliary graph from G_h) | `route/026_SCORE00067.candidate.json.gz` |
| 27 | 66 | 66 | 13 | 329 | Algorithm 3.10 (auxiliary graph from G_h) | `route/027_SCORE00066.candidate.json.gz` |
| 28 | 64 | 64 | 9 | 303 | Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) | `route/028_SCORE00064.candidate.json.gz` |
| 29 | 62 | 62 | 6 | 205 | Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) | `route/029_SCORE00062.candidate.json.gz` |
| 30 | 57 | 57 | 8 | 257 | Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) | `route/030_SCORE00057.candidate.json.gz` |
| 31 | 56 | 56 | 14 | 451 | Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) | `route/031_SCORE00056.candidate.json.gz` |
| 32 | 54 | 54 | 19 | 551 | Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) | `route/032_SCORE00054.candidate.json.gz` |
| 33 | 42 | 42 | 884 | 29,895 | rays after LP recentering, 6 workers, 20-min round 1 | `route/033_SCORE00042.candidate.json.gz` |
| 34 | 38 | 38 | 1,242 | 45,582 | rays after LP recentering, 6 workers, 20-min round 2 | `route/034_SCORE00038.candidate.json.gz` |
| 35 | 33 | 33 | 55 | 1,847 | Algorithm 3.10 (new auxiliary graph) | `route/035_SCORE00033.candidate.json.gz` |
| 36 | 32 | 32 | 8 | 226 | Algorithm 3.10 (new auxiliary graph) | `route/036_SCORE00032.candidate.json.gz` |
| 37 | 31 | 31 | 12 | 241 | Algorithm 3.10 (new auxiliary graph) | `route/037_SCORE00031.candidate.json.gz` |
| 38 | 25 | 25 | 7 | 279 | Algorithm 3.10 (new auxiliary graph) | `route/038_SCORE00025.candidate.json.gz` |
| 39 | 21 | 21 | 15 | 476 | Algorithm 3.10 (new auxiliary graph) | `route/039_SCORE00021.candidate.json.gz` |
| 40 | 17 | 17 | 23 | 775 | Algorithm 3.10 (new auxiliary graph) | `route/040_SCORE00017.candidate.json.gz` |
| 41 | 12 | 12 | 1,360 | 50,133 | rays after LP recentering, 8 workers, 20-min round 1 | `route/041_SCORE00012.candidate.json.gz` |
| 42 | 8 | 8 | 555 | 19,265 | rays after LP recentering, 8 workers, 20-min round 2 | `route/042_SCORE00008.candidate.json.gz` |
| 43 | 6 | 6 | 816 | 29,448 | rays after LP recentering, 8 workers, 20-min round 3 | `route/043_SCORE00006.candidate.json.gz` |
| 44 | 5 | 5 | 853 | 30,541 | rays after LP recentering, 8 workers, 20-min round 4 | `route/044_SCORE00005.candidate.json.gz` |
| 45 | 0 | 0 | 30 | 927 | Algorithm 3.9, one more ring released, k = 12, tau = 300; 15 dependences, then a height | `route/045_SCORE00000.candidate.json.gz` |

*Fibres changed*: degree-two fibres whose selected pair differs from the previous state. *Cubic fibres changed*: cubic fibres whose sets of standard monomials differ.

Legs and commands:

- leg 1: start — `src/t53/framing.py --priority recorded; qtflag realize`
- leg 2: rays, pipeline with shared pool (8 workers, 2.6 h) — `src/t53/rediscover.sh runs/t35_berggren --seed-priority recorded --hours 3 --workers 8`
- leg 3: rays, pipeline with shared pool and region phases (8 workers, 11.6 h) — `src/t53/rediscover.sh runs/t35_berggren2 --from SCORE2452 --hours 12 --workers 8`
- leg 4: plain rays, 8 independent workers, 30-min — `test/t35_methods/plain_descent.py … --workers 8`
- leg 5: Algorithm 3.10 (auxiliary graph from G_h) — `pair_search pairsearch … --aux-max-excess 1000000 --aux-seconds 2400 --max-released 12000`
- leg 6: Algorithm 3.10 (same auxiliary graph, resumed after the recentering hang) — `pair_search pairsearch … --aux AUXILIARY_step000 --certificates dependences.json`
- leg 7: rays after LP recentering, 6 workers, 20-min — `test/t35_methods/plain_descent.py … --recentre`
- leg 8: Algorithm 3.10 (new auxiliary graph) — `test/t35_methods/alternate.py … --pair-first (phase 2)`
- leg 9: Algorithm 3.10 (new auxiliary graph) — `test/t35_methods/alternate.py (phase 4)`
- leg 10: rays after LP recentering, 8 workers, 20-min — `test/t35_methods/alternate.py (phase 5)`
- leg 11: Algorithm 3.9, one more ring released, k = 12, tau = 300; 15 dependences, then a height — `pair_search pairsearch … --aux-max-excess -1 --max-released 60000 --max-vars 400000 --max-triangles 6000000 --repair-retries 300`
