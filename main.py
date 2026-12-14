"""Exact minimum vertex cover for batches of graphs with N <= 40.

Strategy, per graph:
  * Dense graphs go straight to a bitset branch-and-bound maximum-clique
    search (BBMC style) on the complement graph; the cover size is
    N - alpha, where alpha is the maximum independent set size.
  * Sparse graphs first pass through exact kernel reductions that preserve
    the answer with a known offset: isolated vertices drop out, a leaf
    forces its parent into some minimum cover, a degree-2 vertex whose
    neighbours are adjacent forces both neighbours in, and a degree-2
    vertex with non-adjacent neighbours is folded into a single vertex
    (tau(G) = tau(folded) + 1).  The reduced graph is split into connected
    components; bipartite components are solved exactly by Koenig's
    theorem (maximum matching), the rest by the same clique search.
"""
import os

# Exact solver: worst case exponential in the component size (NP-hard),
# but bitmask colouring bounds prune hard at N <= 40; memory is O(N).
MAX_VERTICES = 40


def max_clique_size(n, adj):
    """Maximum clique in the complement of the graph given by adj masks,
    i.e. the size of a maximum independent set of the original graph."""
    if n <= 1:
        return n
    assert n <= MAX_VERTICES, n
    full = (1 << n) - 1
    cadj = [full ^ adj[i] ^ (1 << i) for i in range(n)]
    # Cheap lower bound: greedy cliques grown from the four vertices of
    # highest complement degree, always extending with the lowest bit.
    best = 0
    starts = sorted(range(n), key=lambda x: -cadj[x].bit_count())[:4]
    for s in starts:
        c = 1
        cand = cadj[s]
        while cand:
            v = (cand & -cand).bit_length() - 1
            c += 1
            cand &= cadj[v]
        if c > best:
            best = c

    def expand(p, depth):
        nonlocal best
        # Greedy colouring of the complement graph over p (bitset form):
        # colour classes are independent sets there, so depth + colour is
        # an upper bound on any clique reachable through that vertex.
        verts = []
        colors = []
        color = 0
        rest = p
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                rest ^= lsb
                avail ^= lsb
                avail &= ~cadj[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_p = p & cadj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p &= ~(1 << v)

    expand(full, 0)
    return best


def solve_sparse(n, adj):
    """Kernel reductions + components + Koenig / clique search."""
    adj = adj[:]
    alive = (1 << n) - 1
    ans = 0
    changed = True
    while changed:
        changed = False
        cc = alive
        while cc:
            lsb = cc & -cc
            v = lsb.bit_length() - 1
            cc ^= lsb
            if not (alive >> v) & 1:
                continue
            nb = adj[v] & alive
            d = nb.bit_count()
            if d == 0:
                alive ^= lsb
                changed = True
            elif d == 1:
                # Some minimum cover contains the leaf's parent.
                p = nb.bit_length() - 1
                ans += 1
                alive &= ~((1 << p) | lsb)
                changed = True
            elif d == 2:
                a = (nb & -nb).bit_length() - 1
                b = (nb ^ (1 << a)).bit_length() - 1
                if (adj[a] >> b) & 1:
                    # Triangle: some minimum cover contains both a and b.
                    ans += 2
                    alive &= ~((1 << a) | (1 << b) | lsb)
                else:
                    # Degree-2 folding: merge a, b, v into v, whose
                    # neighbours become (N(a) | N(b)) minus {a, b, v}.
                    new_nb = (adj[a] | adj[b]) & alive & ~((1 << a) | (1 << b) | lsb)
                    ww = new_nb
                    while ww:
                        l2 = ww & -ww
                        w = l2.bit_length() - 1
                        ww ^= l2
                        adj[w] = (adj[w] & ~((1 << a) | (1 << b))) | lsb
                    adj[v] = new_nb
                    adj[a] = 0
                    adj[b] = 0
                    alive &= ~((1 << a) | (1 << b))
                    ans += 1
                changed = True
    rest = alive
    while rest:
        seed = (rest & -rest).bit_length() - 1
        comp = 1 << seed
        col = [1 << seed, 0]
        frontier = 1 << seed
        turn = 0
        while frontier:
            nxt = 0
            cc = frontier
            while cc:
                lsb = cc & -cc
                v = lsb.bit_length() - 1
                cc ^= lsb
                nxt |= adj[v]
            nxt &= alive & ~comp
            turn ^= 1
            col[turn] |= nxt
            comp |= nxt
            frontier = nxt
        rest &= ~comp
        verts = []
        cc = comp
        while cc:
            lsb = cc & -cc
            verts.append(lsb.bit_length() - 1)
            cc ^= lsb
        k = len(verts)
        if k <= 1:
            continue
        bip = True
        for c in col:
            cc = c
            while cc:
                lsb = cc & -cc
                v = lsb.bit_length() - 1
                cc ^= lsb
                if adj[v] & c:
                    bip = False
                    break
            if not bip:
                break
        if bip:
            # Koenig: minimum cover = maximum matching (Kuhn's algorithm).
            match_r = {}

            def try_k(u, seen):
                nb = adj[u] & comp
                while nb:
                    lsb = nb & -nb
                    w = lsb.bit_length() - 1
                    nb ^= lsb
                    if w in seen:
                        continue
                    seen.add(w)
                    if w not in match_r or try_k(match_r[w], seen):
                        match_r[w] = u
                        return True
                return False

            cc = col[0]
            while cc:
                lsb = cc & -cc
                u = lsb.bit_length() - 1
                cc ^= lsb
                if try_k(u, set()):
                    ans += 1
        else:
            pos = {v: i for i, v in enumerate(verts)}
            sub = [0] * k
            for i, v in enumerate(verts):
                mm = 0
                nb = adj[v] & comp
                while nb:
                    lsb = nb & -nb
                    u = lsb.bit_length() - 1
                    nb ^= lsb
                    mm |= 1 << pos[u]
                sub[i] = mm
            ans += k - max_clique_size(k, sub)
    return ans


def solve(n, adj):
    m = 0
    for a in adj:
        m += a.bit_count()
    if m > 6 * n:  # average degree above 3: reductions rarely fire
        return n - max_clique_size(n, adj)
    return solve_sparse(n, adj)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    out = []
    cache = {}
    i = 1
    for _ in range(data[0]):
        n = data[i]
        m = data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = data[i]
            v = data[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        key = (n, tuple(adj))
        ans = cache.get(key)
        if ans is None:
            ans = solve(n, adj)
            cache[key] = ans
        out.append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
