"""Duplicates, differences and coupling blocks of winner graphs; splicing blocks between graphs.

Given a reference graph R = G_h, with realizing height h, and a degree-three-clean donor graph F,
the differing fibres decompose into coupling blocks through their possible cubic carriers in the
union of the two edge sets. This includes mixed carriers absent from either graph alone.
Adopting a block's F rows affects only its coupled cubic targets. The height constraints can
still couple different blocks: gate each proposed union, or gate successive adoptions against
the updated reference graph. The recorded reference graph of excess 31 and verified flag
triangulation at distance 27 gave five blocks, four of which were realized together at excess 5.
See docs/SEARCH_ON_PAIRS.md for the distinction between candidates and verified triangulations.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .model import Geometry

__all__ = ["duplicates", "delta", "coupling_blocks", "splice", "block_ledger"]


def duplicates(G: Geometry, rows):
    """(target keys with ≥ 2 carriers, their counts) in the winner graph `rows`."""
    stats, uq, uc = G.d3(rows, with_targets=True)
    dup = uc >= 2
    return uq[dup], uc[dup], stats


def delta(G: Geometry, rows_a, rows_b):
    """Fibres where two winner graphs differ (free fibres only)."""
    return np.flatnonzero((rows_a != rows_b) & ~G.square_forced)


def _carriers_touching(G: Geometry, rows_union_edges, fibre_rows_of_interest):
    """Cubic targets whose carriers (in the graph with the given edge set) use a row of interest.
    Returns (target_keys, row_ids) pairs."""
    E = rows_union_edges
    a = np.minimum(E[:, 0], E[:, 1])
    b = np.maximum(E[:, 0], E[:, 1])
    B = G._bits(a, b)
    K = G.key
    interest = np.zeros(G.M, dtype=bool)
    interest[fibre_rows_of_interest] = True
    keys, rows = [], []
    for i, x in G.common_neighbours(B, a, b):
        keep = x > b[i]
        ai, bi, xi = a[i[keep]], b[i[keep]], x[keep]
        tk = K[ai] + K[bi] + K[xi]
        for u, v in ((ai, bi), (ai, xi), (bi, xi)):
            r = G.row_of(u, v)
            hit = interest[r]
            keys.append(tk[hit])
            rows.append(r[hit])
    r_e = G.row_of(a, b)
    hit = interest[r_e]
    for tk in (2 * K[a] + K[b], K[a] + 2 * K[b]):
        keys.append(tk[hit])
        rows.append(r_e[hit])
    return np.concatenate(keys), np.concatenate(rows)


def coupling_blocks(G: Geometry, rows_R, rows_F, dup_keys=None):
    """The coupling blocks of Δ(R, F).

    Returns a list of dicts sorted by size (largest first), each with `name` (A, B, C, ...), `fibres`
    (the Δ fibres of the block), `dups` (indices into `dup_keys` of the anchor duplicates coupled to the
    block) and `dup_keys`.  Two Δ fibres are coupled when some cubic target has a carrier through a row
    of each, in the union graph of R's and F's rows.
    """
    if dup_keys is None:
        dup_keys, _, _ = duplicates(G, rows_R)
    D = delta(G, rows_R, rows_F)
    m = len(D)
    if m == 0:
        return []
    union_rows = np.unique(np.r_[rows_R[~G.square_forced], rows_F[~G.square_forced]])
    E = np.stack([G.pa[union_rows], G.pb[union_rows]], axis=1)
    interest = np.r_[rows_R[D], rows_F[D]]
    keys, rows = _carriers_touching(G, E, interest)
    # map rows back to Δ positions
    pos_of_row = {}
    for j, g in enumerate(D.tolist()):
        pos_of_row[int(rows_R[g])] = j
        pos_of_row[int(rows_F[g])] = j
    fpos = np.array([pos_of_row[int(r)] for r in rows.tolist()], dtype=np.int64)
    uy, yi = np.unique(keys, return_inverse=True)
    A = coo_matrix((np.ones(len(fpos), dtype=np.int8), (fpos, m + yi)), shape=(m + len(uy),) * 2)
    _, lab = connected_components(A, directed=False)
    blocks = {}
    for j, g in enumerate(D.tolist()):
        blocks.setdefault(int(lab[j]), {"fibres": [], "dups": []})["fibres"].append(int(g))
    dup_pos = np.searchsorted(uy, dup_keys)
    for i, y in enumerate(dup_keys.tolist()):
        k = dup_pos[i]
        if k < len(uy) and uy[k] == y:
            c = int(lab[m + k])
            if c in blocks:
                blocks[c]["dups"].append(i)
    out = sorted(blocks.values(), key=lambda b: (-len(b["fibres"]), b["fibres"][0]))
    names = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for j, b in enumerate(out):
        b["name"] = names[j] if j < len(names) else f"B{j}"
        b["dup_keys"] = [int(dup_keys[i]) for i in b["dups"]]
    return out


def splice(G: Geometry, rows_base, rows_donor, fibres):
    """A copy of `rows_base` with the listed fibres set to the donor's rows."""
    X = rows_base.copy()
    f = np.asarray(fibres, dtype=np.int64)
    X[f] = rows_donor[f]
    return X


def block_ledger(G: Geometry, rows_R, rows_F, *, label_R="anchor", label_F="flag"):
    """A JSON-ready ledger: anchor duplicates with their carriers, Δ fibres, blocks and the rows involved."""
    dup_keys, dup_counts, stats = duplicates(G, rows_R)
    blocks = coupling_blocks(G, rows_R, rows_F, dup_keys)
    D = delta(G, rows_R, rows_F)
    return {
        "schema": "qtflag.block_ledger.v1", "problem": G.name, "anchor": label_R, "flag": label_F,
        "anchor_excess": stats["excess"], "anchor_missing": stats["missing"],
        "duplicates": [{"index": i, "target_key": int(k), "count": int(c)} for i, (k, c) in enumerate(zip(dup_keys.tolist(), dup_counts.tolist()))],
        "delta_fibres": D.tolist(),
        "blocks": [{"name": b["name"], "fibres": b["fibres"], "dups": b["dups"], "size": len(b["fibres"])} for b in blocks],
        "anchor_rows": {int(g): int(rows_R[g]) for g in D.tolist()},
        "flag_rows": {int(g): int(rows_F[g]) for g in D.tolist()},
        "flag_edges": {int(g): [int(G.pa[rows_F[g]]), int(G.pb[rows_F[g]])] for g in D.tolist()},
        "anchor_edges": {int(g): [int(G.pa[rows_R[g]]), int(G.pb[rows_R[g]])] for g in D.tolist()},
    }
