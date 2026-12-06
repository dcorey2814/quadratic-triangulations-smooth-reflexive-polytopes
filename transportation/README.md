# Transportation polytopes: T(3,4) and T(3,5) (paper, Sections 4.2 and 4.4)

T(3,n) is the polytope of nonnegative 3 x n integer matrices with row sums n and column sums 3. For n = 4 and n = 5
no projection passes the test of Section 2.2, so the height search runs on all lattice points, starting from the
edge graph of Berggren's triangulation (Berggren, *Framing triangulations for arbitrary integer flow polytopes*;
[3] in the paper).

| file | |
|---|---|
| `berggren.py` | Berggren's triangulation of T(3,n) as an edge graph: `python3 transportation/berggren.py 4 --out G.json` (8,208 edges, cubic excess 88) or `5` (193,260 edges, cubic excess 11,949) |
| `t34/` | T(3,4) = F.6D.2616: problem file, the recorded starting height, the triangulation found (docs/T34.md) |
| `t35/` | T(3,5) = F.8D.196523: the run driver, route checks, export, and the records of the runs that reached cubic excess 0 (docs/T35.md) |

The certificates themselves are in `certificates/dim6/exceptional` (T(3,4)) and `certificates/dim8/exceptional`
(T(3,5)), and are checked by `certificates/verify.py --ids F.6D.2616 F.8D.196523`.
