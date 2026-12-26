import math
import random
from typing import List, Set, Tuple, Optional


def tour_cost(dist: List[List[float]], tour: List[int]) -> float:
    n = len(tour)
    return sum(dist[tour[i]][tour[(i + 1) % n]] for i in range(n))


def fast_upper_bound(dist: List[List[float]], max_passes: int = 50) -> Tuple[float, List[int]]:
    """Nearest-neighbor + bounded 2-opt to obtain a tight tour upper bound (UB)."""
    n = len(dist)
    unvisited = set(range(1, n))
    tour = [0]
    while unvisited:
        cur = tour[-1]
        nxt = min(unvisited, key=lambda v: dist[cur][v])
        tour.append(nxt)
        unvisited.remove(nxt)

    for _ in range(max_passes):
        improved = False
        for i in range(1, n - 1):
            a, b = tour[i - 1], tour[i]
            for j in range(i + 1, n):
                c, d = tour[j], tour[(j + 1) % n]
                if dist[a][c] + dist[b][d] + 1e-12 < dist[a][b] + dist[c][d]:
                    tour[i : j + 1] = reversed(tour[i : j + 1])
                    b = tour[i]
                    improved = True
        if not improved:
            break

    return tour_cost(dist, tour), tour


def min_one_tree(dist: List[List[float]], pi: List[float]):
    """Compute minimum 1-tree rooted at 0 under shifted weights w_pi in O(n^2)."""
    n = len(dist)
    in_mst = [False] * n
    in_mst[1] = True

    min_w = [float("inf")] * n
    parent = [-1] * n
    for v in range(2, n):
        min_w[v] = dist[1][v] + pi[1] + pi[v]
        parent[v] = 1

    mst_adj: List[List[Tuple[int, float]]] = [[] for _ in range(n)]
    deg = [0] * n
    total = 0.0

    # Dense Prim's MST on vertices {1, ..., n-1}
    for _ in range(n - 2):
        u = -1
        best = float("inf")
        for v in range(1, n):
            if not in_mst[v] and min_w[v] < best:
                best = min_w[v]
                u = v
        in_mst[u] = True
        p = parent[u]
        mst_adj[p].append((u, best))
        mst_adj[u].append((p, best))
        deg[p] += 1
        deg[u] += 1
        total += best

        for v in range(1, n):
            if not in_mst[v]:
                w = dist[u][v] + pi[u] + pi[v]
                if w < min_w[v]:
                    min_w[v] = w
                    parent[v] = u

    # Attach the two cheapest edges incident to root 0
    root_edges = sorted((dist[0][v] + pi[0] + pi[v], v) for v in range(1, n))
    (w_a, a), (w_b, b) = root_edges[0], root_edges[1]
    total += w_a + w_b
    deg[0] += 2
    deg[a] += 1
    deg[b] += 1

    lb = total - 2.0 * sum(pi)
    return lb, deg, mst_adj, (a, b, w_b)


def sparsify_dense_graph(
    dist: List[List[float]], ub: float, max_iter: int = 200
) -> Tuple[List[Set[int]], float]:
    """
    Stage 1: Held-Karp subgradient ascent + exact 1-tree marginal-cost edge deletion.
    Returns (surviving_adjacency_sets, best_lower_bound).
    """
    n = len(dist)
    pi = [0.0] * n
    best_lb = float("-inf")
    best_state = None
    lam = 2.0
    stagnant = 0

    for _ in range(max_iter):
        lb, deg, mst_adj, root_info = min_one_tree(dist, pi)
        if lb > best_lb + 1e-9:
            best_lb = lb
            best_state = (pi.copy(), mst_adj, root_info)
            stagnant = 0
        else:
            stagnant += 1
            if stagnant >= 15:
                lam *= 0.5
                stagnant = 0

        g = [d - 2 for d in deg]
        norm_sq = sum(x * x for x in g)
        if norm_sq == 0 or ub - lb <= 1e-9 or lam < 1e-6:
            break

        step = lam * (ub - lb) / norm_sq
        pi = [pi[i] + step * g[i] for i in range(n)]

    best_pi, mst_adj, (a, b, w_b) = best_state

    # All-pairs max edge weight on MST paths in O(n^2)
    max_on_path = [[0.0] * n for _ in range(n)]
    for start in range(1, n):
        stack = [(start, -1, float("-inf"))]
        while stack:
            u, p, cur_max = stack.pop()
            max_on_path[start][u] = cur_max
            for v, wt in mst_adj[u]:
                if v != p:
                    stack.append((v, u, max(cur_max, wt)))

    # Exact edge elimination: delete (u, v) whenever LB + delta(u, v) > UB
    alive: List[Set[int]] = [set() for _ in range(n)]
    for u in range(n):
        for v in range(u + 1, n):
            w_uv = dist[u][v] + best_pi[u] + best_pi[v]
            if u == 0:
                delta = 0.0 if v in (a, b) else (w_uv - w_b)
            else:
                delta = w_uv - max_on_path[u][v]

            if best_lb + delta <= ub + 1e-7:
                alive[u].add(v)
                alive[v].add(u)

    return alive, best_lb


def _forced_components(forced: List[Set[int]], n: int) -> List[int]:
    comp = [-1] * n
    cid = 0
    for start in range(n):
        if comp[start] == -1:
            stack = [start]
            comp[start] = cid
            while stack:
                u = stack.pop()
                for v in forced[u]:
                    if comp[v] == -1:
                        comp[v] = cid
                        stack.append(v)
            cid += 1
    return comp


def propagate_dominoes(alive: List[Set[int]], forced: List[Set[int]], n: int) -> bool:
    """
    Stage 2: Forced-edge domino propagation.
    Returns False if the branch hits a degree or subtour contradiction.
    """
    changed = True
    while changed:
        changed = False
        total_forced = sum(len(forced[u]) for u in range(n)) // 2

        # Rule A: Degree saturation — 2 forced edges delete all other incident edges
        for u in range(n):
            if len(forced[u]) > 2 or len(alive[u]) < 2:
                return False
            if len(forced[u]) == 2 and len(alive[u]) > 2:
                for v in list(alive[u]):
                    if v not in forced[u]:
                        alive[u].remove(v)
                        alive[v].remove(u)
                        changed = True

        # Rule B: Forced fall — vertex with only 2 surviving edges locks both in
        for u in range(n):
            if len(alive[u]) < 2:
                return False
            if len(alive[u]) == 2 and len(forced[u]) < 2:
                for v in list(alive[u]):
                    if v not in forced[u]:
                        if len(forced[v]) == 2:
                            return False
                        comp = _forced_components(forced, n)
                        if comp[u] == comp[v] and total_forced < n - 1:
                            return False  # Forced into a premature subtour
                        forced[u].add(v)
                        forced[v].add(u)
                        total_forced += 1
                        changed = True

        # Rule C: Subtour ban — delete any unforced edge closing a loop of size < n
        if total_forced < n - 1:
            comp = _forced_components(forced, n)
            for u in range(n):
                for v in list(alive[u]):
                    if v > u and v not in forced[u] and comp[u] == comp[v]:
                        alive[u].remove(v)
                        alive[v].remove(u)
                        changed = True

    return all(len(alive[u]) >= 2 and len(forced[u]) <= 2 for u in range(n))


def _extract_tour(forced: List[Set[int]]) -> List[int]:
    n = len(forced)
    tour = [0]
    prev, cur = -1, 0
    for _ in range(n - 1):
        nxt = next(v for v in forced[cur] if v != prev)
        tour.append(nxt)
        prev, cur = cur, nxt
    return tour


def solve_tsp_domino(dist: List[List[float]], max_branches: int = 10_000):
    """Full pipeline: 2-opt UB -> Held-Karp Sparsification -> Domino Branch-and-Bound."""
    n = len(dist)
    best_cost, best_tour = fast_upper_bound(dist)
    alive, hk_lb = sparsify_dense_graph(dist, best_cost)

    total_edges = n * (n - 1) // 2
    surviving_edges = sum(len(s) for s in alive) // 2

    # Run initial domino wave before any branching
    forced: List[Set[int]] = [set() for _ in range(n)]
    feasible = propagate_dominoes(alive, forced, n)
    initial_forced = sum(len(s) for s in forced) // 2
    branches = 0
    aborted = False

    def degree2_lb(al: List[Set[int]], fo: List[Set[int]]) -> float:
        total = 0.0
        for u in range(n):
            need = 2 - len(fo[u])
            total += sum(dist[u][v] for v in fo[u])
            if need > 0:
                unforced = sorted(dist[u][v] for v in al[u] if v not in fo[u])
                if len(unforced) < need:
                    return float("inf")
                total += sum(unforced[:need])
        return 0.5 * total

    def search(al: List[Set[int]], fo: List[Set[int]]):
        nonlocal best_cost, best_tour, branches, aborted
        if aborted:
            return
        if not propagate_dominoes(al, fo, n):
            return
        if degree2_lb(al, fo) >= best_cost - 1e-9:
            return

        # Check if dominoes locked the full Hamiltonian cycle
        if all(len(fo[u]) == 2 for u in range(n)):
            t = _extract_tour(fo)
            c = tour_cost(dist, t)
            if c < best_cost - 1e-9:
                best_cost, best_tour = c, t
            return

        if branches >= max_branches:
            aborted = True
            return

        # Branch on tightest undecided node (minimum surviving degree > 2)
        u = min((i for i in range(n) if len(fo[i]) < 2), key=lambda i: len(al[i]))
        v = min((x for x in al[u] if x not in fo[u]), key=lambda x: dist[u][x])
        branches += 1

        # Branch 1: Force (u, v)
        if len(fo[v]) < 2:
            total_fo = sum(len(fo[i]) for i in range(n)) // 2
            comp = _forced_components(fo, n)
            if comp[u] != comp[v] or total_fo == n - 1:
                al1 = [s.copy() for s in al]
                fo1 = [s.copy() for s in fo]
                fo1[u].add(v)
                fo1[v].add(u)
                search(al1, fo1)

        # Branch 2: Forbid (u, v)
        al2 = [s.copy() for s in al]
        fo2 = [s.copy() for s in fo]
        al2[u].remove(v)
        al2[v].remove(u)
        search(al2, fo2)

    if feasible:
        search(alive, forced)

    return {
        "n": n,
        "total_edges": total_edges,
        "surviving_edges": surviving_edges,
        "pruned_pct": 100.0 * (1.0 - surviving_edges / total_edges),
        "initial_domino_forced": initial_forced,
        "hk_lb": hk_lb,
        "best_cost": best_cost,
        "branches": branches,
        "aborted": aborted,
    }


def make_euclidean_graph(n: int, seed: int = 42) -> List[List[float]]:
    rng = random.Random(seed)
    pts = [(rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(n)]
    return [
        [0.0 if i == j else math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]) for j in range(n)]
        for i in range(n)
    ]


def make_adversarial_flat_graph(n: int, seed: int = 42) -> List[List[float]]:
    """One hidden 9.95 tour buried inside identical 9.95 decoy edges."""
    rng = random.Random(seed)
    dist = [[0.0 if i == j else 10.0 for j in range(n)] for i in range(n)]

    # Plant the hidden tour
    hidden = list(range(n))
    rng.shuffle(hidden)
    for i in range(n):
        u, v = hidden[i], hidden[(i + 1) % n]
        dist[u][v] = dist[v][u] = 9.95

    # Bury it in identical 9.95 decoys (~3 extra per node)
    for u in range(n):
        decoys = rng.sample([v for v in range(n) if v != u], 3)
        for v in decoys:
            dist[u][v] = dist[v][u] = 9.95

    return dist


if __name__ == "__main__":
    for n in (20, 30):
        for label, g in [
            (f"Structured Euclidean Dense (n={n})", make_euclidean_graph(n)),
            (f"Adversarial Flat-Weight Dense (n={n})", make_adversarial_flat_graph(n)),
        ]:
            res = solve_tsp_domino(g, max_branches=5000)
            print(f"=== {label} ===")
            print(f"  Edges: {res['total_edges']} -> {res['surviving_edges']} ({res['pruned_pct']:.1f}% deleted)")
            print(f"  Dominoes locked before branching: {res['initial_domino_forced']} / {res['n']}")
            print(f"  Held-Karp LB: {res['hk_lb']:.2f} | Best Tour: {res['best_cost']:.2f}")
            print(f"  Branches used: {res['branches']} | Hit cap: {res['aborted']}\n")
