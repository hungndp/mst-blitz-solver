"""Exact minimum spanning tree total, built for speed.

Reads the single graph file in /input and writes the answer to the
matching file in /output (falling back to stdin/stdout when /input is
absent, which only happens in local testing).

Strategy, by graph shape:
  * The whole file is parsed into a flat list of ints with the C JSON
    scanner from the standard library (the input format is plain
    decimal integers separated by single spaces and newlines, so
    turning separators into commas yields a JSON array).  Any failure
    falls back to map(int, data.split()).
  * Dense graphs (m > n^2 / 4, so n is at most ~630) use Prim's
    algorithm on a min-weight adjacency matrix; relaxing is a
    C-level map(min, ...) over one matrix row.
  * Graphs whose weights are all tiny (detected cheaply from the
    file size, confirmed with max()) use counting sort by weight.
  * Everything else uses Kruskal over edges packed into single ints
    (w << 32 | u << 16 | v; the brief caps n at 50,000, so each
    endpoint fits in 16 bits): sorting plain ints beats sorting
    (w, u, v) tuples, then union-find by rank with path halving,
    stopping as soon as the tree is complete.  The counting-sort
    buckets likewise hold packed (u << 16 | v) ints.

Weights and the total are exact Python ints throughout, so totals
past 2^63 are written in full.  Loops never join the tree (their
ends already share a root; the Prim diagonal is reset to infinity),
and a graph that never completes a spanning tree answers -1.
"""

import os
import sys

try:
    from _json import make_scanner as _make_scanner
except ImportError:  # pragma: no cover - _json ships with CPython
    _make_scanner = None


class _ScannerContext:
    """The attribute bundle json's C scanner reads from its context."""

    object_hook = None
    object_pairs_hook = None
    parse_float = float
    parse_int = int
    parse_constant = None
    strict = True
    memo = {}


_scan = _make_scanner(_ScannerContext()) if _make_scanner else None
_DENSE_FACTOR = 4  # dense when m * factor exceeds n squared
_TINY_WEIGHT_CAP = 4096  # counting-sort ceiling for small weights
_COUNTING_MIN_EDGES = 5000  # below this, plain sorting is cheaper
_SEPARATORS = bytes.maketrans(b" \n", b",,")


def _parse_ints(data):
    """Parse every integer in the input into one flat list."""
    if _scan is not None:
        try:
            text = "[" + data.translate(_SEPARATORS).decode().rstrip(",") + "]"
            return _scan(text, 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))


def _kruskal_sorted(n, us, vs, ws):
    # Packed edges: one int per edge, weight in the high bits, so a
    # plain int sort orders by weight (ties by endpoints, harmless).
    edges = [(w << 32) | (u << 16) | v for w, u, v in zip(ws, us, vs)]
    edges.sort()
    parent = list(range(n))
    rank = bytearray(n)
    total = 0
    taken = 0
    need = n - 1
    for e in edges:
        ru = (e >> 16) & 65535
        v = e & 65535
        while parent[ru] != ru:
            parent[ru] = parent[parent[ru]]
            ru = parent[ru]
        rv = v
        while parent[rv] != rv:
            parent[rv] = parent[parent[rv]]
            rv = parent[rv]
        if ru != rv:
            if rank[ru] < rank[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            if rank[ru] == rank[rv]:
                rank[ru] += 1
            total += e >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _kruskal_counting(n, us, vs, ws, wmax):
    buckets = [[] for _ in range(wmax + 1)]
    for w, u, v in zip(ws, us, vs):
        buckets[w].append((u << 16) | v)
    parent = list(range(n))
    rank = bytearray(n)
    total = 0
    taken = 0
    need = n - 1
    for w, bucket in enumerate(buckets):
        for e in bucket:
            ru = e >> 16
            v = e & 65535
            while parent[ru] != ru:
                parent[ru] = parent[parent[ru]]
                ru = parent[ru]
            rv = v
            while parent[rv] != rv:
                parent[rv] = parent[parent[rv]]
                rv = parent[rv]
            if ru != rv:
                if rank[ru] < rank[rv]:
                    ru, rv = rv, ru
                parent[rv] = ru
                if rank[ru] == rank[rv]:
                    rank[ru] += 1
                total += w
                taken += 1
                if taken == need:
                    return total
    return -1


def _prim_matrix(n, us, vs, ws):
    inf = 1 << 62  # every real weight is below this
    mat = [[inf] * n for _ in range(n)]
    for u, v, w in zip(us, vs, ws):
        row = mat[u]
        if w < row[v]:
            row[v] = w
            mat[v][u] = w
    for i in range(n):
        mat[i][i] = inf
    dist = mat[0][:]
    used = bytearray(n)
    used[0] = 1
    total = 0
    taken = 1
    while taken < n:
        d = min(dist)
        if d >= inf:
            return -1
        u = dist.index(d)
        if used[u]:
            # A relaxation lowered an already-taken vertex again;
            # park it back at infinity and pick the next minimum.
            dist[u] = inf
            continue
        used[u] = 1
        total += d
        taken += 1
        if taken == n:
            break
        dist = list(map(min, dist, mat[u]))
        dist[u] = inf
    return total


def solve(data):
    nl = data.find(b"\n")
    head = (data[:nl] if nl >= 0 else data).split()
    n = int(head[0])
    m = int(head[1]) if len(head) > 1 else 0
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    nums = _parse_ints(data)
    us = nums[2::3]
    vs = nums[3::3]
    ws = nums[4::3]
    return _dispatch_by_shape(n, m, data, us, vs, ws)


def _dispatch_by_shape(n, m, data, us, vs, ws):
    """Pick Prim, counting Kruskal, or sorted Kruskal by graph shape."""
    if m * _DENSE_FACTOR > n * n:
        return _prim_matrix(n, us, vs, ws)
    if m > _COUNTING_MIN_EDGES and len(data) < 16 * m:
        wmax = max(ws)
        if wmax <= _TINY_WEIGHT_CAP:
            return _kruskal_counting(n, us, vs, ws, wmax)
    return _kruskal_sorted(n, us, vs, ws)


def _answer_text(data):
    """Render the exact answer as one newline-terminated line."""
    return str(solve(data)) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = None
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        answer = _answer_text(data)
        try:
            with open("/output/" + out_name, "w") as fh:
                fh.write(answer)
        except FileNotFoundError:
            os.makedirs("/output", exist_ok=True)
            with open("/output/" + out_name, "w") as fh:
                fh.write(answer)
    else:
        sys.stdout.write(_answer_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
