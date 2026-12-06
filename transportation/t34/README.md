# T(3,4) = F.6D.2616 (paper, Section 4.2; docs/T34.md)

| file | |
|---|---|
| `T34.problem.json` | the problem file of src/height_search: the 415 lattice points in polyDB's coordinates (lexicographic), the 12 facets, no hyperplanes, normalized volume 25,020 |
| `framing_start.py` | the edge graph of Berggren's triangulation (transportation/berggren.py, cubic excess 88) and integer heights realizing it, from a linear program for (3.2) |
| `framing_start.json.gz` | the starting height of the recorded run |
| `height_search_qt.json` | the triangulation found from it by the height search in 106 moves: points, edges, 25,020 maximal simplices, small integer heights; its heights are those of `certificates/dim6/exceptional` |

```bash
cc -O3 -march=native -std=gnu11 -fPIC -shared -o src/height_search/libqtn.so src/height_search/qtncore.c
python3 src/height_search/height_search.py --problem transportation/t34/T34.problem.json \
    --anchor transportation/t34/framing_start.json.gz --output run --seed 1 \
    --then-repair --auto-regions --stall-region 120 --formal-every 0
python3 certificates/verify.py --ids F.6D.2616
```
