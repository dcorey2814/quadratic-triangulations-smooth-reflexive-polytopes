#!/usr/bin/env python3
"""T(3,4) = F.6D.2616 (paper, Section 4.2): the starting graph and a starting height for the height search.

    python3 transportation/t34/framing_start.py      # writes transportation/t34/framing_start.regenerated.json.gz

The starting graph is the edge graph of Berggren's framing triangulation (transportation/berggren.py, n = 4):
8,208 edges, cubic excess 88.  A linear programme for (3.2) (the recentering LP of src/search_on_pairs) gives
integer heights that realize it.  Then

    python3 src/height_search/height_search.py --problem transportation/t34/T34.problem.json \
        --anchor transportation/t34/framing_start.json.gz --output run --seed 1 \
        --then-repair --auto-regions --stall-region 120 --formal-every 0

reaches cubic excess 0 after 106 moves (Algorithm 3.8 with k = 12; 80 to 528 moves over seeds 1-40).  The
recorded start transportation/t34/framing_start.json.gz (2026-11-18) is the one these numbers refer to; the
linear programme has many optimal solutions, so a regenerated start realizes the same graph with other heights
and the number of moves from it differs.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "transportation" / "t34"
sys.path[:0] = [str(ROOT / "src" / "search_on_pairs"), str(ROOT / "transportation")]
from search_on_pairs.model import Geometry  # noqa: E402
from search_on_pairs.recentre import centre_graph  # noqa: E402
import berggren  # noqa: E402

prob = json.loads((D / "T34.problem.json").read_text())
tables = berggren.t34_tables(prob["points"], prob["facets"])[:, :, berggren.T34_COLUMN_ORDER]
edges = berggren.framing_edges(tables, berggren.RECORDED_PRIORITY[4])
berggren.check_one_edge_per_fibre(prob["points"], edges)
G = Geometry(str(D / "T34.problem.json"))
rows = G.rows_from_edges(edges)
print("Berggren's graph: %d edges, cubic excess %d" % (len(edges), G.d3(rows)["excess"]))
for gap in (2, 16, 64):
    hz, rep = centre_graph(G, rows, seconds=600, target_gap=gap, log=print)
    if hz is not None:
        hz = np.asarray(hz, dtype=np.int64); hz -= hz.min()
        r2, mg, ties = G.winners(hz, strict=False)
        assert ties == 0 and np.array_equal(r2, rows)
        out = D / "framing_start.regenerated.json.gz"
        with gzip.open(out, "wt") as f:
            json.dump({"regular_height_vector": [int(x) for x in hz]}, f)
        print("wrote", out, "; max height", int(hz.max()), "least difference", mg)
        break
