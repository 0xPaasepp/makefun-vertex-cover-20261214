"""Exact minimum vertex cover sizes for batches of undirected graphs.

Revision: added this module summary during packaging; the solver
itself is unchanged. Components are solved as maximum independent
sets by the exact method that fits each component's shape.
"""

import os
import sys

BIT = [1 << i for i in range(40)]


def _lean(adj, closed, mask):
    """Exact maximum independent set size of the induced subgraph on mask.

    Branch and bound over bitmasks: vertices of degree at most one are
    taken at once, a degree-two vertex branches into taking it or taking
    both of its neighbours (the folding branch; if the neighbours are
    adjacent, taking the vertex itself is safe), and otherwise the
    search branches on a vertex of maximum degree, taking it or not.
    """
    add = 0
    while True:
        m = mask
        bv = -1
        bd = -1
        leaf = -1
        d2 = -1
        d2n = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                leaf = v
                break
            if d == 2 and d2 < 0:
                d2 = v
                d2n = nb
            if d > bd:
                bd = d
                bv = v
        if leaf < 0:
            break
        add += 1
        mask &= ~closed[leaf]
        if not mask:
            return add
    if not mask:
        return add
    if d2 >= 0:
        nb = d2n
        lsb = nb & -nb
        if adj[lsb.bit_length() - 1] & nb:
            return add + 1 + _lean(adj, closed, mask & ~(nb | BIT[d2]))
        rem = nb | BIT[d2]
        mm = nb
        while mm:
            lsb = mm & -mm
            rem |= adj[lsb.bit_length() - 1]
            mm ^= lsb
        a = 2 + _lean(adj, closed, mask & ~rem)
        b = 1 + _lean(adj, closed, mask & ~(nb | BIT[d2]))
        return add + (a if a > b else b)
    a = 1 + _lean(adj, closed, mask & ~closed[bv])
    b = _lean(adj, closed, mask & ~BIT[bv])
    return add + (a if a > b else b)


def _clique_alpha(adj, mask):
    """Maximum independent set size, as a maximum clique of the complement.

    Bitmask branch and bound with a greedy colouring bound on the
    complement graph (each colour class is a clique of the original
    graph, so the colour count bounds any independent set).
    """
    cadj = [0] * 40
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cadj[v] = mask & ~adj[v] & ~lsb
    avail = mask
    best = 0
    while avail:
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        best += 1
        avail &= ~(adj[v] | lsb)

    def expand(rsize, cand):
        nonlocal best
        order = []
        colors = []
        color = 0
        p = cand
        while p:
            color += 1
            av = p
            while av:
                lsb = av & -av
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                p &= ~lsb
                av &= ~lsb
                av &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(rsize + 1, new_cand)
            elif rsize + 1 > best:
                best = rsize + 1
            cand &= ~BIT[v]

    expand(0, mask)
    return best


def _perm_clique_alpha(adj, mask, degs):
    """_clique_alpha after relabelling vertices by increasing degree.

    The colouring bound is much tighter in that order on irregular
    sparse and medium graphs.
    """
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: degs[v])
    pos = [0] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    adj2 = [0] * len(verts)
    for i, v in enumerate(verts):
        mm = adj[v] & mask
        nm = 0
        while mm:
            lsb = mm & -mm
            nm |= BIT[pos[lsb.bit_length() - 1]]
            mm ^= lsb
        adj2[i] = nm
    return _clique_alpha(adj2, (1 << len(verts)) - 1)


def _bip_alpha(adj, mask):
    """Independent set size if the induced subgraph is bipartite, else None.

    Koenig's theorem: the minimum vertex cover of a bipartite graph is
    a maximum matching, found here with Kuhn's augmenting paths.
    """
    left = 0
    seen = 0
    rest = mask
    while rest:
        frontier = rest & -rest
        parity = 0
        while frontier:
            if parity == 0:
                left |= frontier
            seen |= frontier
            rest &= ~frontier
            expand = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nb = adj[v] & mask
                if nb & frontier:
                    return None
                expand |= nb
            frontier = expand & ~seen
            parity ^= 1
    match_r = [-1] * 40
    seen_stamp = [0] * 40
    stamp = [0]

    def try_k(u):
        mm = adj[u] & mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if seen_stamp[v] == stamp[0]:
                continue
            seen_stamp[v] = stamp[0]
            if match_r[v] < 0 or try_k(match_r[v]):
                match_r[v] = u
                return True
        return False

    verts = []
    m = left
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    matching = 0
    for u in verts:
        stamp[0] += 1
        if try_k(u):
            matching += 1
    return mask.bit_count() - matching


def _component_alpha(adj, closed, mask):
    pop = mask.bit_count()
    if pop <= 1:
        return pop
    degs = [0] * 40
    degsum = 0
    maxd = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        d = (adj[v] & mask).bit_count()
        degs[v] = d
        degsum += d
        if d > maxd:
            maxd = d
    if degsum == 0:
        return pop
    avg = degsum / pop
    if avg <= 4.2:
        if avg >= 2.2:
            a = _bip_alpha(adj, mask)
            if a is not None:
                return a
        return _lean(adj, closed, mask)
    var = 0.0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        diff = degs[v] - avg
        var += diff * diff
    var /= pop
    if avg <= 7.5 and var >= 1.5:
        a = _bip_alpha(adj, mask)
        if a is not None:
            return a
    if var >= 1.5 and (avg <= 9.0 or (avg <= 13.0 and maxd <= avg * 1.6)):
        return _perm_clique_alpha(adj, mask, degs)
    return _clique_alpha(adj, mask)


def solve_one(n, adj):
    """Size of a minimum vertex cover of one graph given by adjacency masks."""
    closed = [adj[i] | BIT[i] for i in range(n)]
    alpha = 0
    rest = (1 << n) - 1
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            expand = 0
            f = frontier
            while f:
                l2 = f & -f
                expand |= adj[l2.bit_length() - 1]
                f ^= l2
            frontier = expand & rest & ~comp
            comp |= frontier
        alpha += _component_alpha(adj, closed, comp)
        rest &= ~comp
    return n - alpha


def solve_data(data):
    ints = list(map(int, data.split()))
    if not ints:
        return []
    answers = []
    p = 1
    for _ in range(ints[0]):
        n = ints[p]
        m = ints[p + 1]
        p += 2
        adj = [0] * n
        end = p + 2 * m
        while p < end:
            u = ints[p]
            v = ints[p + 1]
            p += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(solve_one(n, adj))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        if data:
            out = "\n".join(map(str, solve_data(data)))
            sys.stdout.write(out + "\n")
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    out = "\n".join(map(str, solve_data(data))) + "\n"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(out.encode())


if __name__ == "__main__":
    main()
