"""ctypes wrapper for libqtn.so: the exact quadratic-triangulation search engine for an arbitrary lattice point set.

The engine state is global (one point set per process).  `init(points, walls)` builds the tables; `Engine()` is the
object interface used by the search code; the module globals N, D, NF, NP, NT are set by `init`.

A *problem* is a JSON file with
    {"name": ..., "dimension": d, "points": [[x_1..x_d], ...], "facets": [[b, a_1..a_d], ...] (b + a.x >= 0),
     "walls": [[c_0, c_1..c_d], ...]}
The `*.terminal.json` chain terminals (schema `hpps_coordinate_terminal_v1`) have exactly these keys and load unchanged.
"""
import ctypes, gzip, json, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LIB = os.environ.get("QTN_LIB", str(HERE / "libqtn.so"))
N = D = NF = 0; NP = NT = 0
_ready = False

_lib = ctypes.CDLL(LIB)
i64, i32, u64, vp, dbl = ctypes.c_int64, ctypes.c_int32, ctypes.c_uint64, ctypes.c_void_p, ctypes.c_double
_lib.qt_init_points.restype = i32; _lib.qt_init_points.argtypes = [vp, i32, i32]
_lib.qt_init_points2.restype = i32; _lib.qt_init_points2.argtypes = [vp, i32, i32, vp, i32]
_lib.qt_set_walls.restype = i64; _lib.qt_set_walls.argtypes = [vp, i32]
_lib.qt_illegal.restype = i64
_lib.qt_pair_illegal.restype = i32; _lib.qt_pair_illegal.argtypes = [i64]
_lib.qt_dim.restype = i32; _lib.qt_points.restype = i32; _lib.qt_fibres.restype = i32
_lib.qt_pairs.restype = i64; _lib.qt_targets.restype = i64
_lib.qt_coords.argtypes = [i32, vp]
_lib.qt_load.restype = i32
_lib.qt_check.restype = i32
_lib.qt_excess.restype = i64; _lib.qt_missing.restype = i64; _lib.qt_edges.restype = i64
_lib.qt_hash.restype = u64
_lib.qt_pair_a.restype = i32; _lib.qt_pair_a.argtypes = [i64]
_lib.qt_pair_b.restype = i32; _lib.qt_pair_b.argtypes = [i64]
_lib.qt_pair_index.restype = i64; _lib.qt_pair_index.argtypes = [i32, i32]
_lib.qt_pair_fibre.restype = i32; _lib.qt_pair_fibre.argtypes = [i64]
_lib.qt_fibre_start.restype = i32; _lib.qt_fibre_start.argtypes = [i32]
_lib.qt_fibre_end.restype = i32; _lib.qt_fibre_end.argtypes = [i32]
_lib.qt_winner.restype = i32; _lib.qt_winner.argtypes = [i32]
_lib.qt_adjacent.restype = i32; _lib.qt_adjacent.argtypes = [i32, i32]
_lib.qt_degree.restype = i32; _lib.qt_degree.argtypes = [i32]
_lib.qt_key.restype = i64; _lib.qt_key.argtypes = [i32]
_lib.qt_get_heights.argtypes = [vp]; _lib.qt_set_heights.argtypes = [vp]
_lib.qt_height_bits.restype = i32
_lib.qt_get_winners.argtypes = [vp]
_lib.qt_pairs_ab.argtypes = [vp, i64, vp, vp]
_lib.qt_count_of_key.restype = i32; _lib.qt_count_of_key.argtypes = [i64]
_lib.qt_target_key.restype = i64; _lib.qt_target_key.argtypes = [i32]
_lib.qt_scan.restype = i64; _lib.qt_scan.argtypes = [vp, vp, i32, i32, vp, vp, vp, vp, vp, vp, vp, vp]
_lib.qt_mexcess.restype = i64; _lib.qt_mmissing.restype = i64
_lib.qt_set_fmask.restype = i64; _lib.qt_set_fmask.argtypes = [vp, i64, i64]
_lib.qt_add_fmask.restype = i64; _lib.qt_add_fmask.argtypes = [vp, i64, i64]
_lib.qt_clear_mask.restype = i64
_lib.qt_fval.restype = i64; _lib.qt_fval.argtypes = [vp, i32]
_lib.qt_set_target.restype = i64; _lib.qt_set_target.argtypes = [vp]
_lib.qt_agree.restype = i64
_lib.qt_penalty_energy.restype = i64
_lib.qt_set_penalty.argtypes = [i32, i32]
_lib.qt_get_penalty.restype = i32; _lib.qt_get_penalty.argtypes = [i32]
_lib.qt_count.restype = i32; _lib.qt_count.argtypes = [i32]
_lib.qt_target_index.restype = i32; _lib.qt_target_index.argtypes = [i64]
_lib.qt_defect_targets.restype = i64; _lib.qt_defect_targets.argtypes = [vp, i64]
_lib.qt_defect_targets_masked.restype = i64; _lib.qt_defect_targets_masked.argtypes = [vp, i64]
_lib.qt_commit.restype = i32; _lib.qt_commit.argtypes = [vp, vp, i32, i32, i32]
_lib.qt_centre.restype = dbl; _lib.qt_centre.argtypes = [u64]
_lib.qt_centre_mode.restype = dbl; _lib.qt_centre_mode.argtypes = [u64, i32]
_lib.qt_try_halve.restype = i32
_lib.qt_min_gap_bits.restype = i32; _lib.qt_min_gap_bits.argtypes = [vp]
_lib.qt_defects.restype = i64; _lib.qt_defects.argtypes = [vp, i64]
_lib.qt_common.restype = i32; _lib.qt_common.argtypes = [i32, i32, vp, i32]
_lib.qt_force_generic.argtypes = [i32]
_lib.qt_formal_scan.restype = i64; _lib.qt_formal_scan.argtypes = [vp, i64, i64, vp]
_lib.qt_formal_delta.argtypes = [i32, i32, vp, vp]
_lib.qt_flip.restype = i32; _lib.qt_flip.argtypes = [i32, i32]
_lib.qt_formal_scan_cost.restype = i64; _lib.qt_formal_scan_cost.argtypes = [vp, dbl, dbl, vp, i64]
_lib.qt_formal_pairs.restype = i64; _lib.qt_formal_pairs.argtypes = [vp, i32, vp, i64, i64]
_lib.qt_formal_scan_marked.restype = i64; _lib.qt_formal_scan_marked.argtypes = [vp, i64, vp, i64]
_lib.qt_check_cache.restype = i32
_lib.qt_scale_up.argtypes = [i32]


def read_json(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)


def init(points, walls=None, facets=None):
    """Build the engine tables for a point set (N x D integer array). Returns (N, D, NF, NP, NT). Once per process.
    With facets (rows [b, a_1..a_D], b + a.x >= 0) the cubic targets are the lattice points of 3P (box enumeration when
    the box is small); without, the sumset P+P+P."""
    global N, D, NF, NP, NT, _ready
    P = np.ascontiguousarray(np.asarray(points, dtype=np.int32))
    if P.ndim != 2: raise ValueError("points must be N x D")
    if _ready:
        if P.shape != (N, D): raise RuntimeError("engine already initialised with a different point set")
        return N, D, NF, NP, NT
    t0 = time.time()
    if facets is not None and len(facets):
        Fr = np.ascontiguousarray(np.asarray(facets, dtype=np.int64).reshape(-1, P.shape[1] + 1))
        st = _lib.qt_init_points2(P.ctypes.data, P.shape[0], P.shape[1], Fr.ctypes.data, Fr.shape[0])
    else:
        st = _lib.qt_init_points(P.ctypes.data, P.shape[0], P.shape[1])
    if st != 0: raise RuntimeError(f"qt_init_points failed ({st})")
    N, D, NF, NP, NT = _lib.qt_points(), _lib.qt_dim(), _lib.qt_fibres(), _lib.qt_pairs(), _lib.qt_targets()
    _ready = True
    if os.environ.get("QTN_VERBOSE"): print(f"qtn: N={N} D={D} NF={NF} NP={NP} NT={NT} ({time.time() - t0:.1f}s)", file=sys.stderr)
    if walls: set_walls(walls)
    return N, D, NF, NP, NT


def set_walls(rows):
    """rows: list of affine functionals [c0, c1..cD]; a pair is illegal when its ends lie strictly on opposite sides.
    Returns the number of illegal pairs."""
    R = np.ascontiguousarray(np.asarray(rows, dtype=np.int64).reshape(-1, D + 1))
    return _lib.qt_set_walls(R.ctypes.data, R.shape[0])


def load_problem(path):
    """Return dict(name, dimension, points (N x D int array), facets (rows [b, a..]), walls (rows [c0, c..]))."""
    p = read_json(path)
    pts = np.asarray(p["points"], dtype=np.int64)
    d = int(p.get("dimension", pts.shape[1]))
    return {"name": p.get("name") or p.get("polydb_id") or Path(path).name.split(".terminal")[0],
            "dimension": d, "points": pts, "facets": [list(map(int, r)) for r in p.get("facets", [])],
            "walls": [list(map(int, r)) for r in p.get("walls", [])], "path": str(path)}


def heights_to_bytes(heights):
    return b"".join(int(x).to_bytes(16, "little", signed=True) for x in heights)


def bytes_to_heights(buf):
    return [int.from_bytes(buf[16 * i:16 * i + 16], "little", signed=True) for i in range(N)]


class Engine:
    """Thin object interface over the (single, global) C state."""
    def __init__(self):
        if not _ready: raise RuntimeError("call qtn.init(points) first")
    @property
    def N(self): return N
    @property
    def D(self): return D
    @property
    def NF(self): return NF
    @property
    def NT(self): return NT

    def set_heights(self, heights):
        _lib.qt_set_heights(heights_to_bytes(heights))

    def heights(self):
        buf = ctypes.create_string_buffer(16 * N)
        _lib.qt_get_heights(buf)
        return bytes_to_heights(buf.raw)

    def load(self): return _lib.qt_load()
    def check(self): return _lib.qt_check()

    @property
    def excess(self): return _lib.qt_excess()
    @property
    def missing(self): return _lib.qt_missing()       # missing targets + illegal (wall-crossing) winners
    @property
    def illegal(self): return _lib.qt_illegal()
    @property
    def edges(self): return _lib.qt_edges()
    @property
    def hash(self): return _lib.qt_hash()
    @property
    def height_bits(self): return _lib.qt_height_bits()

    def winners(self):
        out = np.zeros(NF, dtype=np.int32); _lib.qt_get_winners(out.ctypes.data); return out
    def counts(self):
        """number of standard monomials in every cubic fibre (uint8, NT), or None with a library built before 2026-11-22"""
        if not hasattr(_lib, "qt_get_counts"): return None
        out = np.zeros(NT, dtype=np.uint8); _lib.qt_get_counts(ctypes.c_void_p(out.ctypes.data)); return out

    def pair_arrays(self):
        """(PA, PB): endpoints of every pair index"""
        PA = np.fromiter((_lib.qt_pair_a(p) for p in range(NP)), dtype=np.int32, count=NP)
        PB = np.fromiter((_lib.qt_pair_b(p) for p in range(NP)), dtype=np.int32, count=NP)
        return PA, PB

    def edge_list(self):
        w = np.ascontiguousarray(self.winners())
        a = np.zeros(NF, dtype=np.int32); b = np.zeros(NF, dtype=np.int32)
        _lib.qt_pairs_ab(w.ctypes.data, NF, a.ctypes.data, b.ctypes.data)
        m = a != b
        return sorted(zip(a[m].tolist(), b[m].tolist()))

    def coords(self, i):
        out = (ctypes.c_int * D)(); _lib.qt_coords(i, out); return list(out)

    def points(self):
        return np.array([self.coords(i) for i in range(N)], dtype=np.int64)

    def fval(self, c, v):
        """value of the affine functional c = [c0, c1..cD] at point v"""
        a = np.ascontiguousarray(np.asarray(c, dtype=np.int64)); return _lib.qt_fval(a.ctypes.data, v)

    def fvals(self, c):
        P = self.points(); c = np.asarray(c, dtype=np.int64); return c[0] + P @ c[1:]

    def scan(self, verts, coefs, max_walls):
        k = len(verts)
        v = np.ascontiguousarray(np.array(verts, dtype=np.int32)); c = np.ascontiguousarray(np.array(coefs, dtype=np.int64))
        ex = np.zeros(max_walls, dtype=np.int64); mi = np.zeros(max_walls, dtype=np.int64)
        hs = np.zeros(max_walls, dtype=np.uint64); stop = ctypes.c_int(0); pe = np.zeros(max_walls, dtype=np.int64)
        n = _lib.qt_scan(v.ctypes.data, c.ctypes.data, k, max_walls, ex.ctypes.data, mi.ctypes.data, hs.ctypes.data, ctypes.byref(stop), pe.ctypes.data, None, None, None)
        return ex[:n], mi[:n], hs[:n], stop.value, pe[:n]

    def scan_all(self, verts, coefs, max_walls):
        """excess, missing(+illegal), hash, stop, penalty energy, masked excess/missing, target agreement per chamber"""
        k = len(verts)
        v = np.ascontiguousarray(np.array(verts, dtype=np.int32)); c = np.ascontiguousarray(np.array(coefs, dtype=np.int64))
        ex = np.zeros(max_walls, dtype=np.int64); mi = np.zeros(max_walls, dtype=np.int64); hs = np.zeros(max_walls, dtype=np.uint64)
        stop = ctypes.c_int(0); pe = np.zeros(max_walls, dtype=np.int64); mex = np.zeros(max_walls, dtype=np.int64); mmi = np.zeros(max_walls, dtype=np.int64); ag = np.zeros(max_walls, dtype=np.int64)
        n = _lib.qt_scan(v.ctypes.data, c.ctypes.data, k, max_walls, ex.ctypes.data, mi.ctypes.data, hs.ctypes.data, ctypes.byref(stop), pe.ctypes.data, mex.ctypes.data, mmi.ctypes.data, ag.ctypes.data)
        return ex[:n], mi[:n], hs[:n], stop.value, pe[:n], mex[:n], mmi[:n], ag[:n]

    def set_target(self, pairs):
        if pairs is None: return _lib.qt_set_target(None)
        a = np.ascontiguousarray(np.asarray(pairs, dtype=np.int32)); assert a.shape == (NF,)
        self._target_buf = a
        return _lib.qt_set_target(a.ctypes.data)
    @property
    def agree(self): return _lib.qt_agree()
    @property
    def mexcess(self): return _lib.qt_mexcess()
    @property
    def mmissing(self): return _lib.qt_mmissing()

    def set_fmask(self, c, lo, hi):
        """mask = targets t with lo <= 3*c0 + sum c_i x_i(t) <= hi; returns the number of masked targets"""
        a = np.ascontiguousarray(np.asarray(c, dtype=np.int64)); return _lib.qt_set_fmask(a.ctypes.data, int(lo), int(hi))
    def add_fmask(self, c, lo, hi):
        a = np.ascontiguousarray(np.asarray(c, dtype=np.int64)); return _lib.qt_add_fmask(a.ctypes.data, int(lo), int(hi))
    def set_fmasks(self, ranges):
        """union of [(c, lo, hi), ...]; returns the number of masked targets"""
        n = 0
        for i, (c, lo, hi) in enumerate(ranges): n = self.set_fmask(c, lo, hi) if i == 0 else self.add_fmask(c, lo, hi)
        return n
    def clear_mask(self): return _lib.qt_clear_mask()

    @property
    def penalty_energy(self): return _lib.qt_penalty_energy()
    def set_penalty(self, t, v): _lib.qt_set_penalty(t, v)
    def get_penalty(self, t): return _lib.qt_get_penalty(t)
    def count(self, t): return _lib.qt_count(t)
    def target_index(self, key): return _lib.qt_target_index(key)
    def target_key(self, t): return _lib.qt_target_key(t)
    def defect_targets(self):
        cap = max(1 << 16, NT); out = np.zeros(cap, dtype=np.int32)
        n = _lib.qt_defect_targets(out.ctypes.data, cap); return out[:n].copy()
    def defect_targets_masked(self):
        cap = max(1 << 16, NT); out = np.zeros(cap, dtype=np.int32)
        n = _lib.qt_defect_targets_masked(out.ctypes.data, cap); return out[:n].copy()

    def commit(self, verts, coefs, rank, max_doublings=6):
        v = np.ascontiguousarray(np.array(verts, dtype=np.int32)); c = np.ascontiguousarray(np.array(coefs, dtype=np.int64))
        return _lib.qt_commit(v.ctypes.data, c.ctypes.data, len(verts), rank, max_doublings)

    def centre(self, seed=1, mode=0): return _lib.qt_centre_mode(seed, mode)
    def try_halve(self): return _lib.qt_try_halve()
    def min_gap_bits(self):
        c = ctypes.c_int64(0); b = _lib.qt_min_gap_bits(ctypes.byref(c)); return b, c.value

    def defects(self):
        cap = 1 << 20
        while True:
            out = np.zeros(cap, dtype=np.int32)
            n = _lib.qt_defects(out.ctypes.data, cap)
            if n != -1 or cap >= 1 << 28: break
            cap *= 4                                   # a random anchor has ~2·10^5 defects: 1.7M ints
        if n < 0: raise RuntimeError(f"qt_defects error {n}")
        res = []; pos = 0
        for _ in range(n):
            c = int(out[pos]); pos += 1
            res.append([tuple(int(x) for x in out[pos + 3 * i: pos + 3 * i + 3]) for i in range(c)]); pos += 3 * c
        return res

    def common(self, a, b):
        out = np.zeros(N, dtype=np.int32); n = _lib.qt_common(a, b, out.ctypes.data, N); return out[:n].tolist()

    def formal_scan(self, maxdmi=0):
        cap = 1 << 22; out = np.zeros(cap, dtype=np.int64); hist = np.zeros(64, dtype=np.int64)
        n = _lib.qt_formal_scan(out.ctypes.data, cap, maxdmi, hist.ctypes.data)
        return out[:4 * n].reshape(-1, 4), hist
    def formal_scan_marked(self, vertices, max_dex=1):
        vm = np.zeros(N, dtype=np.uint8); vm[list(vertices)] = 1
        cap = 1 << 20; out = np.zeros(3 * cap, dtype=np.int64)
        n = min(_lib.qt_formal_scan_marked(vm.ctypes.data, max_dex, out.ctypes.data, cap), cap)
        return out[:3 * n].reshape(-1, 3)
    def formal_pairs(self, flips, max_dex=-1):
        fl = np.ascontiguousarray(np.array(flips, dtype=np.int32).reshape(-1))
        M = len(fl) // 2; cap = 1 << 18; out = np.zeros(4 * cap, dtype=np.int64)
        n = min(_lib.qt_formal_pairs(fl.ctypes.data, M, out.ctypes.data, cap, max_dex), cap)
        return out[:4 * n].reshape(-1, 4)
    def flip(self, f, q): return _lib.qt_flip(f, q)
    def formal_scan_cost(self, vertices, lam=1.5, maxcost=3.0):
        vm = np.zeros(N, dtype=np.uint8); vm[list(vertices)] = 1
        cap = 1 << 20; out = np.zeros(4 * cap, dtype=np.int64)
        n = min(_lib.qt_formal_scan_cost(vm.ctypes.data, float(lam), float(maxcost), out.ctypes.data, cap), cap)
        return out[:4 * n].reshape(-1, 4)
    def formal_delta(self, f, q):
        dex = ctypes.c_int64(0); dmi = ctypes.c_int64(0)
        _lib.qt_formal_delta(f, q, ctypes.byref(dex), ctypes.byref(dmi)); return dex.value, dmi.value
    def pair(self, p): return (_lib.qt_pair_a(int(p)), _lib.qt_pair_b(int(p)))
    def pair_index(self, a, b): return _lib.qt_pair_index(a, b)
    def pair_illegal(self, p): return bool(_lib.qt_pair_illegal(int(p)))
    def normalize(self): _lib.qt_normalize()
    def force_generic(self, x): _lib.qt_force_generic(1 if x else 0)
    def check_cache(self): return _lib.qt_check_cache()
    def scale_up(self, bits): _lib.qt_scale_up(bits)
    def adjacent(self, a, b): return bool(_lib.qt_adjacent(a, b))
    def degree(self, a): return _lib.qt_degree(a)


def load_candidate(path):
    """A candidate file carries `regular_height_vector` (our schema) or `heights` (the RUT schema `regular_unimodular_hpps_v1`)."""
    p = read_json(path)
    hs = p.get("regular_height_vector") or p.get("heights")
    hs = [int(x) for x in hs]
    if len(hs) != N: raise ValueError(f"{path}: {len(hs)} heights for {N} points")
    eng = Engine(); eng.set_heights(hs); st = eng.load()
    return eng, p, st
