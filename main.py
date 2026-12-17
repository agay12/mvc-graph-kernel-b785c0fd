import os, sys


def _popcount(x):
    return bin(x).count("1")


def _is_bipartite(alive, adj):
    colour = {}
    for s in range(len(adj)):
        if not (alive >> s) & 1 or s in colour:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            c = colour[v] ^ 1
            m = adj[v] & alive
            while m:
                b = m & -m
                m ^= b
                u = b.bit_length() - 1
                if u not in colour:
                    colour[u] = c
                    stack.append(u)
                elif colour[u] != c:
                    return False
    return True


def _max_matching_bip(alive, adj):
    side = {}
    left = []
    for s in range(len(adj)):
        if not (alive >> s) & 1 or s in side:
            continue
        side[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if side[v] == 0:
                left.append(v)
            m = adj[v] & alive
            while m:
                b = m & -m
                m ^= b
                u = b.bit_length() - 1
                if u not in side:
                    side[u] = side[v] ^ 1
                    stack.append(u)
    match_r = {}

    def try_kuhn(v, seen):
        m = adj[v] & alive
        while m:
            b = m & -m
            m ^= b
            u = b.bit_length() - 1
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u)
            if w is None or try_kuhn(w, seen):
                match_r[u] = v
                return True
        return False

    m = 0
    for v in left:
        if try_kuhn(v, set()):
            m += 1
    return m


def _greedy_clique(n, adj):
    """Greedy clique as an initial lower bound for max clique."""
    best = 0
    order = sorted(range(n), key=lambda v: -_popcount(adj[v]))
    rem = (1 << n) - 1
    for v in order:
        if not (rem >> v) & 1:
            continue
        clique = 1 << v
        cand = adj[v] & rem
        m = cand
        while m:
            b = m & -m
            m ^= b
            u = b.bit_length() - 1
            if adj[u] & clique == clique:
                clique |= b
        best = max(best, _popcount(clique))
        rem &= ~clique
        if rem == 0:
            break
    # simple second pass: grow singletons
    for v in range(n):
        if not (rem >> v) & 1:
            continue
        clique = 1 << v
        cand = adj[v] & rem
        while cand:
            # add highest-degree compatible
            bestu, bestd = -1, -1
            m = cand
            while m:
                b = m & -m
                m ^= b
                u = b.bit_length() - 1
                if adj[u] & clique == clique:
                    d = _popcount(adj[u] & cand)
                    if d > bestd:
                        bestd, bestu = d, u
            if bestu < 0:
                break
            clique |= 1 << bestu
            cand &= adj[bestu]
        best = max(best, _popcount(clique))
        rem &= ~clique
    return best


def _max_clique(n, adj):
    """Tomita-style branch and bound max clique with greedy colouring bound.
    adj: list of neighbour bitmasks over 0..n-1."""
    best = _greedy_clique(n, adj)

    def expand(P, size):
        nonlocal best
        # candidates sorted by degree within P, descending
        vs = []
        m = P
        while m:
            b = m & -m
            m ^= b
            v = b.bit_length() - 1
            vs.append((_popcount(adj[v] & P), v))
        vs.sort(reverse=True)
        # greedy colouring: colour classes are independent sets
        classes = []
        colour = {}
        for d, v in vs:
            placed = False
            for ci in range(len(classes)):
                if adj[v] & classes[ci] == 0:
                    classes[ci] |= 1 << v
                    colour[v] = ci + 1
                    placed = True
                    break
            if not placed:
                classes.append(1 << v)
                colour[v] = len(classes)
        order = sorted(vs, key=lambda t: -colour[t[1]])
        for d, v in order:
            if size + colour[v] <= best:
                return
            NP = P & adj[v]
            if NP == 0:
                if size + 1 > best:
                    best = size + 1
            else:
                expand(NP, size + 1)
            P &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best


def solve_component(n, adj):
    """Exact minimum vertex cover size of one connected component.
    adj: list of neighbour bitmasks over 0..n-1."""
    if n == 1:
        return 0
    alive = (1 << n) - 1
    if _is_bipartite(alive, adj):
        return _max_matching_bip(alive, adj)
    # MVC(G) = n - alpha(G) = n - omega(complement G)
    # omega of a disjoint union is the sum over its connected components:
    # decompose the complement first, then max-clique each part.
    comp = [((1 << n) - 1) & ~(1 << v) & ~adj[v] for v in range(n)]
    seen = 0
    alpha = 0
    for s in range(n):
        if (seen >> s) & 1:
            continue
        part = []
        stack = [s]
        seen |= 1 << s
        while stack:
            v = stack.pop()
            part.append(v)
            m = comp[v] & ~seen
            while m:
                b = m & -m
                m ^= b
                u = b.bit_length() - 1
                seen |= b
                stack.append(u)
        k = len(part)
        if k == 1:
            if alpha < 1:
                alpha = 1
            continue
        idx = {v: i for i, v in enumerate(part)}
        padj = [0] * k
        for v in part:
            mv = comp[v]
            while mv:
                b = mv & -mv
                mv ^= b
                u = b.bit_length() - 1
                padj[idx[v]] |= 1 << idx[u]
        w = _max_clique(k, padj)
        if w > alpha:
            alpha = w
    return n - alpha


def solve_graph(n, edges):
    adj = [0] * n
    eset = set()
    for u, v in edges:
        if u == v:
            continue
        if u > v:
            u, v = v, u
        if (u, v) in eset:
            continue
        eset.add((u, v))
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    seen = 0
    total = 0
    for s in range(n):
        if (seen >> s) & 1:
            continue
        comp = []
        stack = [s]
        seen |= 1 << s
        while stack:
            v = stack.pop()
            comp.append(v)
            m = adj[v] & ~seen
            while m:
                b = m & -m
                m ^= b
                u = b.bit_length() - 1
                seen |= b
                stack.append(u)
        if len(comp) == 1:
            continue
        idx = {v: i for i, v in enumerate(comp)}
        k = len(comp)
        cadj = [0] * k
        for v in comp:
            mv = adj[v]
            while mv:
                b = mv & -mv
                mv ^= b
                u = b.bit_length() - 1
                cadj[idx[v]] |= 1 << idx[u]
        total += solve_component(k, cadj)
    return total


def pick_input():
    for base in (os.environ.get("MAKEFUN_INPUT_DIR"), "/input"):
        if base and os.path.isdir(base):
            cands = sorted(f for f in os.listdir(base) if f.endswith(".in"))
            if cands:
                return os.path.join(base, cands[0])
    return None


def main():
    src = pick_input()
    data = open(src).read() if src else sys.stdin.read()
    tokens = data.split()
    pos = 0
    T = int(tokens[pos]); pos += 1
    out = []
    for _ in range(T):
        n = int(tokens[pos]); m = int(tokens[pos + 1]); pos += 2
        es = []
        for _ in range(m):
            u = int(tokens[pos]); v = int(tokens[pos + 1]); pos += 2
            es.append((u, v))
        out.append(str(solve_graph(n, es)))
    res = "\n".join(out) + "\n"
    od = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if os.path.isdir(od) and src:
        name = os.path.basename(src)
        if name.endswith(".in"):
            name = name[:-3] + ".out"
        with open(os.path.join(od, name), "w") as f:
            f.write(res)
    else:
        sys.stdout.write(res)


if __name__ == "__main__":
    main()
