"""Write problems/F8D196523.json: the 3x5 transportation polytope T((5,5,5),(3,3,3,3,3)) as a generic problem
(15 coordinates, points in the engine's lexicographic order, facets x_ij >= 0, no walls)."""
import json, itertools
pts = []
def rec(col, r, cur):
    if col == 5:
        if r == [5, 5, 5]: pts.append(list(cur))
        return
    left = 4 - col
    for a in range(4):
        for b in range(4 - a):
            c = 3 - a - b
            t = [r[0] + a, r[1] + b, r[2] + c]
            if max(t) > 5 or any(x + 3 * left < 5 for x in t): continue
            cur[col] = a; cur[5 + col] = b; cur[10 + col] = c
            rec(col + 1, t, cur)
rec(0, [0, 0, 0], [0] * 15)
pts.sort()
facets = [[0] + [1 if i == j else 0 for i in range(15)] for j in range(15)]
json.dump({"name": "F8D196523", "dimension": 8, "ambient": 15, "points": pts, "facets": facets, "walls": [],
           "coordinate_names": [f"x{r+1}{c+1}" for r in range(3) for c in range(5)]}, open("problems/F8D196523.json", "w"))
print(len(pts), "points")
