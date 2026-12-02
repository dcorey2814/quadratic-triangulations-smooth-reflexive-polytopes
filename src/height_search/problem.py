"""Problem description for the generic engine: a lattice point set with its facets and walls, and the affine
functionals that define search regions.

Region functionals (labels used in --mask / --region / --regions specs and in reports):
    F<i>   facet i of the problem file: value b_i + a_i . x   (0 on the facet, > 0 inside)
    C<i>   coordinate i: value x_i
    W<i>   wall i: value c_0 + c . x   (0 on the wall hyperplane; the triangulation must refine it)
A spec is 'LABEL:LO-HI' (a target is in the mask when the functional summed over its three points lies in [LO, HI];
a point is in the move region when its value lies in [LO, HI]); a union joins specs with '+' or ','.
A bare integer label means C<i> (the cell syntax of the first, T(3,5)-specific version: '7:6-9' = 'C7:6-9').
"""
import hashlib, json, re
from pathlib import Path
import numpy as np
import qtn

CUR = None


class Problem:
    def __init__(self, path):
        self.path = str(path)
        d = qtn.load_problem(path)
        self.name = d["name"]; self.points = np.asarray(d["points"], dtype=np.int64)
        self.N, self.D = self.points.shape
        self.facets = d["facets"]; self.walls = d["walls"]
        self.sha256 = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        self.raw = qtn.read_json(path)
        self.coordinate_names = self.raw.get("coordinate_names") or [f"x{i}" for i in range(self.D)]
        # region functionals
        self.funcs = []        # (label, kind, row)
        for i, r in enumerate(self.facets): self.funcs.append((f"F{i}", "facet", [int(x) for x in r]))
        for i in range(self.D): self.funcs.append((f"C{i}", "coord", [0] + [1 if j == i else 0 for j in range(self.D)]))
        for i, r in enumerate(self.walls): self.funcs.append((f"W{i}", "wall", [int(x) for x in r]))
        self.label_index = {lab: k for k, (lab, _, _) in enumerate(self.funcs)}
        rows = np.array([r for _, _, r in self.funcs], dtype=np.int64)           # nf x (D+1)
        self.FVAL = rows[:, 0][None, :] + self.points @ rows[:, 1:].T             # N x nf: value of functional k at point v
        self.fmin = self.FVAL.min(axis=0); self.fmax = self.FVAL.max(axis=0)
        # a facet functional must be >= 0 on all points and vanish somewhere
        for k, (lab, kind, r) in enumerate(self.funcs):
            if kind == "facet" and (self.fmin[k] < 0 or self.fmin[k] != 0):
                raise ValueError(f"{lab}: facet functional has minimum {self.fmin[k]} on the points (expected 0)")

    # ---- region specs
    def fid(self, label):
        label = str(label).strip()
        if re.fullmatch(r"\d+", label): label = "C" + label
        if label not in self.label_index: raise ValueError(f"unknown functional {label}; known: {', '.join(self.label_index)}")
        return self.label_index[label]

    def parse_range(self, spec):
        """'LABEL:LO-HI[+LABEL:LO-HI...]' -> [(fid, lo, hi), ...]"""
        if spec is None: return None
        out = []
        for part in str(spec).replace("+", ",").split(","):
            lab, rng = part.strip().split(":")
            m = re.fullmatch(r"(-?\d+)-(-?\d+)", rng.strip())
            if not m: raise ValueError(f"bad range {rng!r} (LO-HI)")
            out.append((self.fid(lab), int(m.group(1)), int(m.group(2))))
        return out

    def range_str(self, ranges):
        return "+".join(f"{self.funcs[k][0]}:{lo}-{hi}" for k, lo, hi in ranges) if ranges else None

    def rows(self, ranges):
        """[(row, lo, hi), ...] for qtn.Engine.set_fmasks"""
        return [(self.funcs[k][2], lo, hi) for k, lo, hi in ranges]

    def region_vertices(self, ranges):
        if not ranges: return list(range(self.N))
        m = np.zeros(self.N, dtype=bool)
        for k, lo, hi in ranges: m |= (self.FVAL[:, k] >= lo) & (self.FVAL[:, k] <= hi)
        return [int(v) for v in np.flatnonzero(m)]

    def target_values(self, carriers_first_points):
        """values of every functional at the targets given by one carrier (a, b, c) each: len x nf"""
        P = np.asarray(carriers_first_points, dtype=np.int64)
        return self.FVAL[P[:, 0]] + self.FVAL[P[:, 1]] + self.FVAL[P[:, 2]]

    # ---- candidate regions for the automatic region-first iteration
    def candidate_regions(self, top_depth=3):
        """[(name, mask ranges, region ranges)]: every facet (targets on it; moves on its points), every facet's
        'chimney top' (targets with value >= 3*max - top_depth; moves on the points with value >= max - 1) and every
        wall slice (targets with all three points on the wall; moves on the wall's points)."""
        out = []
        for k, (lab, kind, r) in enumerate(self.funcs):
            if kind == "facet":
                out.append((f"{lab}=0", [(k, 0, 0)], [(k, 0, 0)]))
                mx = int(self.fmax[k])
                if mx >= 3: out.append((f"{lab}top", [(k, 3 * mx - top_depth, 3 * mx)], [(k, mx - 1, mx)]))   # a 'top' needs a facet functional with range >= 3
            elif kind == "wall":
                out.append((f"{lab}=0", [(k, 0, 0)], [(k, 0, 0)]))
        return out

    def defect_table(self, defects, top_depth=3):
        """per candidate region: number of defect targets in its mask (defects = engine.defects())"""
        if not defects: return []
        V = self.target_values([cs[0] for cs in defects])
        rows = []
        for name, mask, region in self.candidate_regions(top_depth):
            k, lo, hi = mask[0]
            rows.append((name, int(((V[:, k] >= lo) & (V[:, k] <= hi)).sum()), mask, region))
        return rows


def load(path, walls=True):
    """Load the problem file and initialise the engine (once per process)."""
    global CUR
    if CUR is not None:
        if CUR.path != str(path): raise RuntimeError("a different problem is already loaded")
        return CUR
    pr = Problem(path)
    qtn.init(pr.points, pr.walls if walls else None, pr.facets)
    CUR = pr
    return pr


def facet_rows_from_points(points):
    """(helper for problem files without facets) not implemented: facets must be given."""
    raise NotImplementedError
