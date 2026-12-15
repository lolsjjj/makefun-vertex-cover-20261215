"""Minimum vertex cover size for a batch of graphs (N <= 40, T <= 64).

Exact hybrid branch-and-reduce over Python integer bitmasks; the answer
for a graph is N - alpha, alpha the size of a maximum independent set.

Sparse and medium graphs (average degree < 12) use a maximum
independent set search:

* connected components are solved separately (isolated vertices are
  free in the independent set);
* a degree-ordered greedy independent set gives the first lower bound;
* reductions: a vertex of degree 0 or 1 is always in some maximum
  independent set, and so is a degree-2 vertex whose neighbours are
  adjacent; a degree-2 vertex with non-adjacent neighbours is folded
  (its neighbours merge into one vertex, alpha grows by exactly 1);
* otherwise branch on a vertex of maximum degree, excluding it first,
  then taking it and deleting its closed neighbourhood;
* a greedy clique cover of the remaining vertices bounds alpha from
  above (an independent set meets each clique at most once) and prunes
  branches that cannot beat the incumbent; the cover computation stops
  early once the bound is too weak to prune.

Dense graphs (average degree >= 12) use Tomita-style maximum clique
search on the complement graph, where alpha is the clique number:
greedy colouring of the complement bounds the clique size, vertices
are expanded in decreasing colour order, and a node budget falls back
to the independent-set search above if the colouring bound ever
proves weak on a structured graph.

Reads the only file in $MAKEFUN_INPUT_DIR (default /input) and writes
the answers, one integer per line, to the matching .out file in
$MAKEFUN_OUTPUT_DIR (default /output).  Duplicate edge lines are
idempotent in the bitmask adjacency.  An empty (or whitespace-only)
input file is not an error: it produces an empty .out file, so a
degenerate batch still yields a well-formed output artifact instead
of crashing on a missing test-case count.
"""

import os

_BIT = [1 << i for i in range(40)]


class _Abort(Exception):
    """Raised when the clique search exceeds its node budget."""


def _alpha(mask0, adj):
    """Size of a maximum independent set inside mask0 (one component)."""
    verts = []
    m = mask0
    while m:
        b = m & -m
        m ^= b
        verts.append(b.bit_length() - 1)
    deg = [0] * 40
    for v in verts:
        deg[v] = (adj[v] & mask0).bit_count()
    verts.sort(key=deg.__getitem__)
    taken = 0
    best = 0
    for v in verts:
        if not adj[v] & taken:
            taken |= 1 << v
            best += 1
    if best == len(verts):
        return best

    def search(mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            pc = mask.bit_count()
            if cur + pc <= best:
                return
            # Scan degrees: apply a forced reduction if one exists,
            # note a foldable degree-2 vertex, and remember a
            # maximum-degree vertex to branch on.
            maxv = -1
            maxd = -1
            maxnb = 0
            foldv = -1
            foldnb = 0
            mm = mask
            forced = False
            while mm:
                b = mm & -mm
                mm ^= b
                v = b.bit_length() - 1
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    cur += 1
                    mask &= ~(b | nb)
                    forced = True
                    break
                if d == 2:
                    x = (nb & -nb).bit_length() - 1
                    y = (nb ^ (1 << x)).bit_length() - 1
                    if adj[x] >> y & 1:
                        cur += 1
                        mask &= ~(b | nb)
                        forced = True
                        break
                    if foldv < 0:
                        foldv = v
                        foldnb = nb
                if d > maxd:
                    maxd = d
                    maxv = v
                    maxnb = nb
            if forced:
                continue
            if foldv >= 0 and pc >= 14:
                # Fold: merge the two neighbours of foldv into a new
                # vertex w; alpha(mask) = 1 + alpha(folded mask).
                x = (foldnb & -foldnb).bit_length() - 1
                y = (foldnb ^ (1 << x)).bit_length() - 1
                w = len(adj)
                wmask = (adj[x] | adj[y]) & mask & ~(foldnb | (1 << foldv))
                adj.append(wmask)
                mm = wmask
                while mm:
                    b = mm & -mm
                    mm ^= b
                    adj[b.bit_length() - 1] |= 1 << w
                search((mask & ~(foldnb | (1 << foldv))) | (1 << w), cur + 1)
                mm = wmask
                while mm:
                    b = mm & -mm
                    mm ^= b
                    adj[b.bit_length() - 1] &= ~(1 << w)
                adj.pop()
                return
            # Greedy clique-cover upper bound on alpha(mask), seeded
            # with the maximum-degree vertex.
            limit = best - cur
            rem = mask ^ (1 << maxv)
            bound = 1
            cand = rem & maxnb
            while cand:
                b = cand & -cand
                rem ^= b
                cand &= adj[b.bit_length() - 1]
            pruned = False
            while rem:
                bound += 1
                if bound > limit:
                    break
                if bound + rem.bit_count() - 1 <= limit:
                    pruned = True
                    break
                b = rem & -rem
                rem ^= b
                cand = rem & adj[b.bit_length() - 1]
                while cand:
                    b2 = cand & -cand
                    rem ^= b2
                    cand &= adj[b2.bit_length() - 1]
            else:
                pruned = bound <= limit
            if pruned:
                return
            # Branch: exclude the maximum-degree vertex first (usually
            # the better side), then take it (tail loop).
            search(mask ^ (1 << maxv), cur)
            cur += 1
            mask &= ~((1 << maxv) | maxnb)

    search(mask0, 0)
    return best


def _cover_mis(n, adj):
    """Minimum vertex cover size via independent sets, per component."""
    adj = list(adj)
    remaining = (1 << n) - 1
    alpha = 0
    while remaining:
        b = remaining & -remaining
        v = b.bit_length() - 1
        if not adj[v]:
            alpha += 1
            remaining ^= b
            continue
        comp = 0
        frontier = b
        while frontier:
            fb = frontier & -frontier
            frontier ^= fb
            if comp & fb:
                continue
            comp |= fb
            frontier |= adj[fb.bit_length() - 1] & remaining & ~comp
        remaining &= ~comp
        alpha += _alpha(comp, adj)
    return n - alpha


def _cover_clique(n, adj):
    """Minimum vertex cover size via maximum clique on the complement.

    Returns None if the node budget is exceeded (caller falls back).
    """
    full = (1 << n) - 1
    hadj = [full ^ adj[v] ^ (1 << v) for v in range(n)]
    hdeg = [h.bit_count() for h in hadj]
    order = sorted(range(n), key=hdeg.__getitem__, reverse=True)
    best = 0
    for s in order[:3]:
        cand = hadj[s]
        cnt = 1
        while cand:
            b = cand & -cand
            cand &= hadj[b.bit_length() - 1]
            cnt += 1
        if cnt > best:
            best = cnt
    nodes = 0

    def color_sort(verts):
        colors = [0] * len(verts)
        classes = []
        for i, v in enumerate(verts):
            hv = hadj[v]
            for ci, cm in enumerate(classes):
                if not hv & cm:
                    classes[ci] = cm | (1 << v)
                    colors[i] = ci + 1
                    break
            else:
                classes.append(1 << v)
                colors[i] = len(classes)
        pairs = sorted(zip(colors, verts))
        return [v for _, v in pairs], [c for c, _ in pairs]

    def expand(size, verts, colors):
        nonlocal best, nodes
        nodes += 1
        if nodes > 2000:
            raise _Abort
        for i in range(len(verts) - 1, -1, -1):
            if size + colors[i] <= best:
                return
            v = verts[i]
            hv = hadj[v]
            new = [u for u in verts[:i] if hv >> u & 1]
            if new:
                nv, nc = color_sort(new)
                expand(size + 1, nv, nc)
            elif size + 1 > best:
                best = size + 1

    verts, colors = color_sort(order)
    try:
        if colors and colors[-1] > best:
            expand(0, verts, colors)
    except _Abort:
        return None
    return n - best


def _cover_size(n, adj):
    """Dispatch: dense graphs try the clique route, the rest use MIS."""
    if n >= 24 and sum(a.bit_count() for a in adj) >= 12 * n:
        ans = _cover_clique(n, adj)
        if ans is not None:
            return ans
    return _cover_mis(n, adj)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(os.listdir(in_dir))
    if not names:
        raise SystemExit("error: no input file in %s" % in_dir)
    name = names[0]
    with open(in_dir + "/" + name, "rb") as f:
        nums = list(map(int, f.read().split()))
    answers = []
    if nums:
        i = 1
        for _ in range(nums[0]):
            n = nums[i]
            m = nums[i + 1]
            i += 2
            adj = [0] * n
            end = i + 2 * m
            for u, v in zip(nums[i:end:2], nums[i + 1:end:2]):
                adj[u] |= _BIT[v]
                adj[v] |= _BIT[u]
            i = end
            answers.append(str(_cover_size(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(out_dir + "/" + out_name, "w") as f:
        if answers:
            f.write("\n".join(answers) + "\n")


main()
