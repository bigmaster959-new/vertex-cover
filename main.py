import os


def _matching(adj, left, right_mask):
    """Maximum bipartite matching size (Kuhn augmenting paths)."""
    match_r = {}

    def augment(u, seen):
        a = adj[u] & right_mask
        while a:
            b = a & -a
            v = b.bit_length() - 1
            a ^= b
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    total = 0
    for u in left:
        if augment(u, set()):
            total += 1
    return total


def _mis_bitset(adj, verts, deg):
    """Maximum independent set size via Tomita branch and bound on the
    complement graph (maximum clique), colouring candidates with
    bitset operations.  Vertices are relabelled so a low index means
    high complement degree, which the colouring picks first; each
    colour class is a clique of the original graph, so an independent
    set takes at most one vertex per class and the colour numbers
    bound every branch."""
    k = len(verts)
    verts = sorted(verts, key=deg.__getitem__)
    pos = [-1] * len(adj)
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        m = 0
        a = adj[v]
        while a:
            b = a & -a
            j = pos[b.bit_length() - 1]
            if j >= 0:
                m |= 1 << j
            a ^= b
        cadj[i] = full ^ m ^ (1 << i)

    # Greedy independent set as a lower bound for pruning.
    best = 0
    blocked = 0
    for i in range(k):
        if not (blocked >> i) & 1:
            best += 1
            blocked |= full ^ cadj[i]

    def colour_sort(mask):
        ordered = []
        colours = []
        colour = 0
        p = mask
        while p:
            colour += 1
            q = p
            while q:
                b = q & -q
                v = b.bit_length() - 1
                ordered.append(v)
                colours.append(colour)
                p ^= b
                q &= ~b
                q &= ~cadj[v]
        return ordered, colours

    def expand(size, cands, colours):
        nonlocal best
        for i in range(len(cands) - 1, -1, -1):
            if size + colours[i] <= best:
                return
            v = cands[i]
            av = cadj[v]
            new_mask = 0
            for u in cands[:i]:
                if (av >> u) & 1:
                    new_mask |= 1 << u
            if new_mask:
                nv, nc = colour_sort(new_mask)
                expand(size + 1, nv, nc)
            elif size + 1 > best:
                best = size + 1

    verts0, colours0 = colour_sort(full)
    if colours0 and colours0[-1] > best:
        expand(0, verts0, colours0)
    return best


def _mis_list(adj, verts):
    """Same Tomita search with list-based colouring; faster on dense
    components, where the complement is sparse and colour classes
    are short."""
    k = len(verts)
    pos = [-1] * len(adj)
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        m = 0
        a = adj[v]
        while a:
            b = a & -a
            j = pos[b.bit_length() - 1]
            if j >= 0:
                m |= 1 << j
            a ^= b
        cadj[i] = full ^ m ^ (1 << i)
    degs = [c.bit_count() for c in cadj]
    order = sorted(range(k), key=degs.__getitem__, reverse=True)
    best = 0
    blocked = 0
    for i in order:
        if not (blocked >> i) & 1:
            best += 1
            blocked |= full ^ cadj[i]

    def colour_sort(cands):
        ordered = []
        colours = []
        rest = cands
        colour = 0
        while rest:
            colour += 1
            class_mask = 0
            nxt = []
            for v in rest:
                if cadj[v] & class_mask == 0:
                    class_mask |= 1 << v
                    ordered.append(v)
                    colours.append(colour)
                else:
                    nxt.append(v)
            rest = nxt
        return ordered, colours

    def expand(size, cands, colours):
        nonlocal best
        for i in range(len(cands) - 1, -1, -1):
            if size + colours[i] <= best:
                return
            v = cands[i]
            av = cadj[v]
            new = [u for u in cands[:i] if (av >> u) & 1]
            if new:
                nv, nc = colour_sort(new)
                expand(size + 1, nv, nc)
            elif size + 1 > best:
                best = size + 1

    verts0, colours0 = colour_sort(order)
    if colours0 and colours0[-1] > best:
        expand(0, verts0, colours0)
    return best


def cover_size(n, adj):
    """Minimum vertex cover size = n - maximum independent set size."""
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    mis = n - active.bit_count()  # isolated vertices are independent

    # Leaf peeling: a leaf belongs to some maximum independent set,
    # so take it and drop it with its only neighbour, repeatedly.
    deg = [adj[v].bit_count() for v in range(n)]
    alive = active
    stack = [v for v in range(n) if deg[v] == 1]
    while stack:
        v = stack.pop()
        if not (alive >> v) & 1 or deg[v] != 1:
            continue
        u = (adj[v] & alive).bit_length() - 1
        mis += 1
        alive &= ~(1 << v)
        alive &= ~(1 << u)
        nb = adj[u] & alive
        while nb:
            b = nb & -nb
            w = b.bit_length() - 1
            deg[w] -= 1
            if deg[w] == 1:
                stack.append(w)
            nb ^= b

    # Solve each remaining connected component on its own; bipartite
    # components fall to Koenig's theorem (cover = maximum matching).
    rest = alive
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        black = seed
        white = 0
        bipartite = True
        cur_black = True
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            if nxt & (black if cur_black else white):
                bipartite = False
            nxt &= rest & ~comp
            if cur_black:
                white |= nxt
            else:
                black |= nxt
            comp |= nxt
            frontier = nxt
            cur_black = not cur_black
        rest &= ~comp
        verts = []
        c = comp
        while c:
            b = c & -c
            verts.append(b.bit_length() - 1)
            c ^= b
        if bipartite:
            left = [v for v in verts if (black >> v) & 1]
            right = [v for v in verts if (white >> v) & 1]
            if len(left) > len(right):
                left, right_mask = right, black
            else:
                right_mask = white
            mis += len(verts) - _matching(adj, left, right_mask)
        elif sum(deg[v] for v in verts) > 14 * len(verts):
            mis += _mis_list(adj, verts)
        else:
            mis += _mis_bitset(adj, verts, deg)
    return n - mis


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = ""
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    idx = 1
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
