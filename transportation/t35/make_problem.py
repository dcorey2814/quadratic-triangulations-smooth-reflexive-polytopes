#!/usr/bin/env python3
"""Write the T((5,5,5),(3,3,3,3,3)) = F.8D.196523 problem file for src/height_search and src/search_on_pairs.

    python3 transportation/t35/make_problem.py [OUT.json]        (default transportation/t35/F8D196523.problem.json)

The lattice points are the 3,391 nonnegative integer 3x5 tables with row sums 5 and column sums 3,
as row-major 15-tuples in lexicographic order (the indexing of every checkpoint and certificate of
the campaign); the facets are x_ij >= 0; there are no walls.  The eight free entries
x_11..x_14, x_21..x_24 identify the affine span with Z^8 (the Julia package's `transportation_system`
uses the same coordinates up to its own row/column convention; `transportation_point` converts).
Also recorded: |3P ∩ Z^15| = 2,883,031 (the exact-once cubic cover universe) and the normalized volume
5,128,095 (the number of maximal simplices of a unimodular triangulation).
"""
import json
import sys


def tables(rows=(5, 5, 5), cols=(3, 3, 3, 3, 3)):
    r, s = len(rows), len(cols)
    out = []
    cur = [0] * (r * s)

    def rec(col, acc):
        if col == s:
            if list(acc) == list(rows):
                out.append(list(cur))
            return
        # distribute cols[col] over the r rows
        def fill(i, remaining):
            if i == r - 1:
                v = remaining
                if acc[i] + v > rows[i]:
                    return
                cur[i * s + col] = v
                acc[i] += v
                rec(col + 1, acc)
                acc[i] -= v
                return
            for v in range(remaining + 1):
                if acc[i] + v > rows[i]:
                    break
                cur[i * s + col] = v
                acc[i] += v
                fill(i + 1, remaining - v)
                acc[i] -= v

        fill(0, cols[col])

    rec(0, [0] * r)
    out.sort()
    return out


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "transportation/t35/F8D196523.problem.json"
    pts = tables()
    assert len(pts) == 3391, len(pts)
    facets = [[0] + [1 if i == j else 0 for i in range(15)] for j in range(15)]
    payload = {
        "name": "F8D196523", "polydb_id": "F.8D.196523",
        "description": "T((5,5,5),(3,3,3,3,3)): 3x5 nonnegative integer tables with row sums 5 and column sums 3, row-major, lexicographic",
        "dimension": 8, "ambient": 15, "points": pts, "facets": facets, "walls": [],
        "coordinate_names": [f"x{r + 1}{c + 1}" for r in range(3) for c in range(5)],
        "affine_lattice_coordinates": [0, 1, 2, 3, 5, 6, 7, 8],
        "cubic_targets": 2883031, "normalized_volume": 5128095,
    }
    with open(out, "w") as f:
        json.dump(payload, f)
    print(len(pts), "points ->", out)


if __name__ == "__main__":
    main()
