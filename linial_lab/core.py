"""Exact small-scale simulation of Linial's conjectures on digraphs.

Reference: Lei, Shi & Yang, "Proof of Linial's conjectures on path
partitions and colourings of digraphs", arXiv:2612.28170 (2026).

Definitions (paper, Section 1).  A digraph has no loops but may contain
2-cycles.  Two vertices are adjacent if there is an arc either way; a set
is stable if no two of its vertices are adjacent.  The s-norm of a family
of pairwise disjoint sets is sum(min(s, |A|)).

  pi_s(D)    = min s-norm of a partition of V into directed paths
  alpha_s(D) = max vertices covered by s disjoint stable sets
  chi_k(D)   = min k-norm of a proper colouring (partition into stable sets)
  lambda_k(D)= max vertices covered by at most k disjoint directed paths

Linial's conjectures (proved in the paper): pi_s <= alpha_s and
chi_k <= lambda_k for every digraph and all positive s, k.  The proof
runs a DFS, deletes the back arcs to get an acyclic H, and shows
pi_s(D) <= pi_s(H) <= alpha_s(D), chi_k(D) <= lambda_k(H) <= lambda_k(D)
(Theorem 1.3).  Stronger orthogonal-colouring versions (Berge; Aharoni-
Hartman-Hoffman) are checked exhaustively at small n here, together with
Corollary 1.8 (k >= floor(n/3) always has an orthogonal colouring with
at most two colour classes of size > 1).

Everything is exact subset DP over bitmasks; standard library only.
A digraph on n vertices is a tuple ``out`` of out-neighbour bitmasks.
"""
from __future__ import annotations

import itertools
import random
from functools import lru_cache


# ---------------------------------------------------------------- basics

def popcount(x: int) -> int:
    return bin(x).count("1")


def arcs(out) -> list:
    return [(u, v) for u in range(len(out)) for v in range(len(out))
            if out[u] >> v & 1]


def converse(out):
    n = len(out)
    rev = [0] * n
    for u, v in arcs(out):
        rev[v] |= 1 << u
    return tuple(rev)


def underlying_adj(out):
    n = len(out)
    adj = [0] * n
    for u, v in arcs(out):
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def is_stable(out, mask: int) -> bool:
    adj = underlying_adj(out)
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        if adj[v] & mask:
            return False
        m ^= lsb
    return True


def stable_masks(out) -> list:
    n = len(out)
    adj = underlying_adj(out)
    res = [0]
    res_set = {0}
    for m in range(1, 1 << n):
        lsb = m & -m
        v = lsb.bit_length() - 1
        rest = m ^ lsb
        if rest in res_set and not (adj[v] & rest):
            res.append(m)
            res_set.add(m)
    return res


def all_paths(out) -> list:
    """All directed simple paths as tuples of vertices."""
    n = len(out)
    res = []

    def extend(path, used):
        res.append(tuple(path))
        last = path[-1]
        nxt = out[last] & ~used
        while nxt:
            lsb = nxt & -nxt
            v = lsb.bit_length() - 1
            path.append(v)
            extend(path, used | lsb)
            path.pop()
            nxt ^= lsb

    for s in range(n):
        extend([s], 1 << s)
    return res


def path_masks(out) -> list:
    seen = {}
    for p in all_paths(out):
        mask = 0
        for v in p:
            mask |= 1 << v
        seen.setdefault(mask, p)
    return sorted(seen)


def is_acyclic(out) -> bool:
    n = len(out)
    indeg = [0] * n
    for u, v in arcs(out):
        indeg[v] += 1
    stack = [v for v in range(n) if indeg[v] == 0]
    seen = 0
    while stack:
        u = stack.pop()
        seen += 1
        m = out[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            indeg[v] -= 1
            if indeg[v] == 0:
                stack.append(v)
            m ^= lsb
    return seen == n


def reachability(out):
    """reach[u] = bitmask of vertices reachable from u (including u)."""
    n = len(out)
    reach = []
    for s in range(n):
        seen = 1 << s
        frontier = [s]
        while frontier:
            u = frontier.pop()
            m = out[u] & ~seen
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                seen |= lsb
                frontier.append(v)
                m ^= lsb
        reach.append(seen)
    return tuple(reach)


# ------------------------------------------------------- exact parameters

class Params:
    """All four parameter profiles of one digraph, by subset DP."""

    def __init__(self, out):
        self.out = tuple(out)
        self.n = n = len(out)
        self.full = (1 << n) - 1
        self.paths = all_paths(out)
        self.pmask = sorted({sum(1 << v for v in p) for p in self.paths})
        self.stable = stable_masks(out)
        self._pi = {}
        self._chi = {}
        self._alpha = None
        self._lambda = None

    # pi_s via Lemma 2.5: n - pi_s = max_j (lambda_j - s*j); the direct
    # partition DP is pi_direct below (tests check they agree).
    def pi(self, s: int) -> int:
        if s == 0 or self.n == 0:
            return 0
        return self.n - max(self.lam(j) - s * j for j in range(self.n + 1))

    def pi_direct(self, s: int) -> int:
        if s == 0 or self.n == 0:
            return 0
        if s in self._pi:
            return self._pi[s]
        pm = self.pmask
        INF = 10 ** 9
        dp = [INF] * (1 << self.n)
        dp[0] = 0
        for mask in range(1, 1 << self.n):
            lsb = mask & -mask
            best = INF
            for p in pm:
                if p & lsb and p & ~mask == 0:
                    val = dp[mask ^ p] + min(s, popcount(p))
                    if val < best:
                        best = val
            dp[mask] = best
        self._pi[s] = dp[self.full]
        return dp[self.full]

    # chi_k via the dual identity n - chi_k = max_j (alpha_j - k*j)
    # (same proof as Lemma 2.5 with stable sets); direct DP is chi_direct.
    def chi(self, k: int) -> int:
        if k == 0 or self.n == 0:
            return 0
        return self.n - max(self.alpha(j) - k * j for j in range(self.n + 1))

    def chi_direct(self, k: int) -> int:
        if k == 0 or self.n == 0:
            return 0
        if k in self._chi:
            return self._chi[k]
        st = [m for m in self.stable if m]
        INF = 10 ** 9
        dp = [INF] * (1 << self.n)
        dp[0] = 0
        for mask in range(1, 1 << self.n):
            lsb = mask & -mask
            best = INF
            for c in st:
                if c & lsb and c & ~mask == 0:
                    val = dp[mask ^ c] + min(k, popcount(c))
                    if val < best:
                        best = val
            dp[mask] = best
        self._chi[k] = dp[self.full]
        return dp[self.full]

    def _cover_profile(self, pieces):
        """best[j] = max vertices covered by at most j disjoint pieces."""
        n = self.n
        INF = 10 ** 9
        by_lsb = [[] for _ in range(n)]
        for p in pieces:
            if p:
                by_lsb[(p & -p).bit_length() - 1].append(p)
        # dp[mask] = min pieces partitioning exactly mask
        dp = [INF] * (1 << n)
        dp[0] = 0
        for mask in range(1, 1 << n):
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            best = INF
            for p in by_lsb[v]:
                if p & ~mask == 0 and dp[mask ^ p] + 1 < best:
                    best = dp[mask ^ p] + 1
            dp[mask] = best
        best = [0] * (n + 1)
        for mask in range(1 << n):
            j = dp[mask]
            if j <= n:
                pc = popcount(mask)
                if pc > best[j]:
                    best[j] = pc
        for j in range(1, n + 1):
            best[j] = max(best[j], best[j - 1])
        return best

    def alpha(self, s: int) -> int:
        if self._alpha is None:
            self._alpha = self._cover_profile(self.stable)
        return self._alpha[min(s, self.n)] if self.n else 0

    def lam(self, k: int) -> int:
        if self._lambda is None:
            self._lambda = self._cover_profile(self.pmask)
        return self._lambda[min(k, self.n)] if self.n else 0

    @property
    def alpha1(self):
        return self.alpha(1)

    @property
    def lambda1(self):
        return self.lam(1)

    def profiles(self):
        rng = range(1, self.n + 1)
        return {
            "pi": [self.pi(s) for s in rng],
            "alpha": [self.alpha(s) for s in rng],
            "chi": [self.chi(k) for k in rng],
            "lambda": [self.lam(k) for k in rng],
        }


def params(out) -> Params:
    return Params(out)


# ------------------------------------------------------------- DFS / H

def dfs_forest(out, root_order=None, adj_order=None):
    """Run the paper's DFS.  Returns (parent, order_visited, back_arcs, H).

    parent[v] = tree parent or -1 for roots.  A back arc uv has v a proper
    ancestor of u in the forest; H = D minus back arcs.
    """
    n = len(out)
    if root_order is None:
        root_order = list(range(n))
    if adj_order is None:
        adj_order = [sorted(v for v in range(n) if out[u] >> v & 1)
                     for u in range(n)]
    parent = [-2] * n
    state = [0] * n  # 0 unvisited, 1 active, 2 finished
    visited = []

    def visit(u):
        state[u] = 1
        visited.append(u)
        for v in adj_order[u]:
            if state[v] == 0:
                parent[v] = u
                visit(v)
        state[u] = 2

    for r in root_order:
        if state[r] == 0:
            parent[r] = -1
            visit(r)

    def ancestors(u):
        res = set()
        p = parent[u]
        while p >= 0:
            res.add(p)
            p = parent[p]
        return res

    back = [(u, v) for u, v in arcs(out) if v in ancestors(u)]
    h = list(out)
    for u, v in back:
        h[u] &= ~(1 << v)
    return parent, visited, back, tuple(h)


def low_set(parent, mask: int) -> int:
    """low(X): vertices of X with no proper descendant in X (Lemma 2.4)."""
    n = len(parent)
    has_desc = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        p = parent[v]
        while p >= 0:
            has_desc |= 1 << p
            p = parent[p]
        m ^= lsb
    return mask & ~has_desc


def is_antichain(parent, mask: int) -> bool:
    return low_set(parent, mask) == mask


def stable_cut_pairs(h):
    """All stable-cut pairs (X, T) of an acyclic digraph H (Def. 2.3):
    X, T disjoint, every H-path with distinct ends in X has an internal
    vertex in T.  Returns list of (x_mask, t_mask) with X nonempty."""
    n = len(h)
    reach = reachability(h)
    # internal vertices of some path u..v: w != u,v, u reaches w, w reaches v,
    # and w lies on a u-v path (in a DAG this is exactly those two conditions
    # plus w not forcing a repeat; check via existence of path through w).
    paths = all_paths(h)
    internal = {}
    for p in paths:
        if len(p) >= 2:
            key = (p[0], p[-1])
            s = internal.setdefault(key, [])
            s.append(set(p[1:-1]))
    res = []
    for x in range(1, 1 << n):
        xs = [v for v in range(n) if x >> v & 1]
        # X must be stable in H (implied, but cheap filter)
        if not is_stable(h, x):
            continue
        rest = [v for v in range(n) if not (x >> v & 1)]
        for t_sub in range(1 << len(rest)):
            t = 0
            for i, v in enumerate(rest):
                if t_sub >> i & 1:
                    t |= 1 << v
            ok = True
            for u in xs:
                for v in xs:
                    if u == v:
                        continue
                    for inn in internal.get((u, v), []):
                        if not any(t >> w & 1 for w in inn):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if ok:
                res.append((x, t))
    return res


# ------------------------------------------------- orthogonal colourings

def path_partitions(out):
    """All partitions of V into directed paths (as tuples of path tuples,
    canonical order by first vertex)."""
    n = len(out)
    by_first = {}
    for p in all_paths(out):
        by_first.setdefault(p[0], []).append(p)
    res = []

    def rec(remaining, chosen):
        if not remaining:
            res.append(tuple(chosen))
            return
        v = min(remaining)
        for p in all_paths(out):
            if v in p and set(p) <= remaining:
                # canonical: only take the path containing v; to avoid
                # duplicates require v be the smallest vertex of p? No:
                # path order matters, v may sit anywhere.  Dedup by
                # forcing the chosen path to be the one containing the
                # smallest remaining vertex -- each partition is then
                # generated exactly once.
                rec(remaining - set(p), chosen + [p])

    rec(set(range(n)), [])
    # dedup (same partition reached via different orderings cannot happen
    # by the smallest-vertex rule, but identical path tuples are unique)
    uniq = []
    seen = set()
    for part in res:
        key = frozenset(part)
        if key not in seen:
            seen.add(key)
            uniq.append(part)
    return uniq


def colourings(out):
    """All proper colourings: partitions into stable sets (frozensets of
    masks)."""
    n = len(out)
    st = [m for m in stable_masks(out) if m]
    res = []

    def rec(remaining, chosen):
        if not remaining:
            res.append(tuple(chosen))
            return
        lsb = remaining & -remaining
        for c in st:
            if c & lsb and c & ~remaining == 0:
                rec(remaining ^ c, chosen + [c])

    rec((1 << n) - 1, [])
    return res


def has_orthogonal_partial(out, partition, s: int) -> bool:
    """Berge: <= s disjoint stable sets, each path P meets min(s,|P|) of
    them.  Exact backtracking assignment of vertices to s slots (or none),
    stable within each slot."""
    n = len(out)
    adj = underlying_adj(out)
    need = [min(s, len(p)) for p in partition]
    path_of = {}
    for i, p in enumerate(partition):
        for v in p:
            path_of[v] = i
    slot_mask = [0] * s
    met = [set() for _ in partition]  # slots meeting each path
    order = list(range(n))

    # vertices that must be covered: paths with |P| <= s need every vertex
    # in a distinct slot; longer paths need s distinct slots somewhere.
    def rec(idx):
        if idx == n:
            return all(len(met[i]) >= need[i] for i in range(len(partition)))
        v = order[idx]
        i = path_of[v]
        # prune: remaining vertices of this path
        remaining_here = sum(1 for w in order[idx:] if path_of[w] == i)
        if len(met[i]) + remaining_here < need[i]:
            return False
        for slot in range(s):
            if slot in met[i]:
                continue  # a second vertex of P in same slot never helps
            if adj[v] & slot_mask[slot]:
                continue
            slot_mask[slot] |= 1 << v
            met[i].add(slot)
            if rec(idx + 1):
                return True
            slot_mask[slot] &= ~(1 << v)
            met[i].discard(slot)
        # leave v uncovered (only useful if its path can still meet need)
        if len(met[i]) + remaining_here - 1 >= need[i]:
            if rec(idx + 1):
                return True
        return False

    return rec(0)


def orthogonal_colouring_exists(out, pack, k: int, max_big=None) -> bool:
    """AHH: proper colouring where every colour class C meets
    min(k, |C|) paths of the given k-pack.  Optionally at most max_big
    classes of size > 1 (Corollary 1.8).  Exact backtracking."""
    n = len(out)
    adj = underlying_adj(out)
    path_of = {}
    for i, p in enumerate(pack):
        for v in p:
            path_of[v] = i
    classes = []  # list of [mask, set of pack paths met]

    def rec(v):
        if v == n:
            if max_big is not None:
                if sum(1 for mask, _ in classes if popcount(mask) > 1) > max_big:
                    return False
            return all(len(met) >= min(k, popcount(mask))
                       for mask, met in classes)
        # join an existing class
        for cls in classes:
            if adj[v] & cls[0]:
                continue
            new_big = (max_big is not None and popcount(cls[0]) == 1)
            cls[0] |= 1 << v
            added = False
            if v in path_of and path_of[v] not in cls[1]:
                cls[1].add(path_of[v])
                added = True
            if rec(v + 1):
                return True
            cls[0] &= ~(1 << v)
            if added:
                cls[1].discard(path_of[v])
        # new class
        classes.append([1 << v, {path_of[v]} if v in path_of else set()])
        if rec(v + 1):
            return True
        classes.pop()
        return False

    return rec(0)


def optimal_packs(out, k: int, limit=None):
    """All families of exactly k disjoint paths covering lambda_k vertices
    (singletons allowed to pad to k).  Recursion on the smallest vertex
    not yet decided: leave it uncovered, or take a path through it."""
    prm = params(out)
    target = prm.lam(k)
    n = len(out)
    paths_through = [[] for _ in range(n)]
    for p in all_paths(out):
        for v in p:
            paths_through[v].append(p)
    res = []

    def rec(decided, used, chosen):
        if limit is not None and len(res) >= limit:
            return
        if len(chosen) > k or popcount(used) > target:
            return
        # upper bound: cover everything undecided
        if popcount(used) + (n - popcount(decided)) < target:
            return
        if decided == (1 << n) - 1:
            if len(chosen) == k and popcount(used) == target:
                res.append(tuple(chosen))
            return
        v = min(w for w in range(n) if not (decided >> w & 1))
        # leave v uncovered
        rec(decided | (1 << v), used, chosen)
        for p in paths_through[v]:
            mask = sum(1 << w for w in p)
            if mask & decided:
                continue
            chosen.append(p)
            rec(decided | mask, used | mask, chosen)
            chosen.pop()

    rec(0, 0, [])
    uniq, seen = [], set()
    for pack in res:
        key = frozenset(pack)
        if key not in seen:
            seen.add(key)
            uniq.append(pack)
    return uniq


# ------------------------------------------------------------- families

def empty_digraph(n):
    return tuple([0] * n)


def complete_digraph(n):
    return tuple(((1 << n) - 1) ^ (1 << u) for u in range(n))


def directed_path(n):
    return tuple((1 << (u + 1)) if u + 1 < n else 0 for u in range(n))


def directed_cycle(n):
    return tuple(1 << ((u + 1) % n) for u in range(n))


def transitive_tournament(n):
    return tuple(sum(1 << v for v in range(u + 1, n)) for u in range(n))


def random_tournament(n, rng):
    out = [0] * n
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < 0.5:
                out[u] |= 1 << v
            else:
                out[v] |= 1 << u
    return tuple(out)


def random_oriented(n, p, rng):
    out = [0] * n
    for u in range(n):
        for v in range(u + 1, n):
            r = rng.random()
            if r < p / 2:
                out[u] |= 1 << v
            elif r < p:
                out[v] |= 1 << u
    return tuple(out)


def random_digraph(n, p, rng):
    out = [0] * n
    for u in range(n):
        for v in range(n):
            if u != v and rng.random() < p:
                out[u] |= 1 << v
    return tuple(out)


def random_dag(n, p, rng, transitive=False):
    order = list(range(n))
    rng.shuffle(order)
    out = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                out[order[i]] |= 1 << order[j]
    if transitive:
        reach = reachability(tuple(out))
        out = [reach[u] & ~(1 << u) for u in range(n)]
    return tuple(out)


def all_digraphs(n):
    pairs = [(u, v) for u in range(n) for v in range(n) if u != v]
    for code in range(1 << len(pairs)):
        out = [0] * n
        for i, (u, v) in enumerate(pairs):
            if code >> i & 1:
                out[u] |= 1 << v
        yield tuple(out)


def all_oriented(n):
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    for code in range(3 ** len(pairs)):
        out = [0] * n
        c = code
        for u, v in pairs:
            r = c % 3
            c //= 3
            if r == 1:
                out[u] |= 1 << v
            elif r == 2:
                out[v] |= 1 << u
        yield tuple(out)


def all_tournaments(n):
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    for code in range(1 << len(pairs)):
        out = [0] * n
        for i, (u, v) in enumerate(pairs):
            if code >> i & 1:
                out[u] |= 1 << v
            else:
                out[v] |= 1 << u
        yield tuple(out)


# ------------------------------------------------------------ heuristics

def greedy_path_partition(out):
    """Repeatedly take a longest path in what remains (Gallai-Milgram
    style greedy).  Returns list of paths."""
    remaining = set(range(len(out)))
    res = []
    paths = sorted(all_paths(out), key=len, reverse=True)
    while remaining:
        for p in paths:
            if set(p) <= remaining:
                res.append(p)
                remaining -= set(p)
                break
    return res


def greedy_stable_cover(out, s):
    """Greedy s stable sets: repeatedly take a maximum stable set of the
    remainder.  Returns covered count."""
    remaining = (1 << len(out)) - 1
    covered = 0
    for _ in range(s):
        best = 0
        for m in stable_masks(out):
            cand = m & remaining
            if is_stable(out, cand) and popcount(cand) > popcount(best):
                best = cand
        covered += popcount(best)
        remaining &= ~best
    return covered


def longest_path_layers(out):
    """GHRV colouring for acyclic digraphs: colour(v) = length (vertices)
    of longest path ending at v.  Returns colour list or None if cyclic."""
    if not is_acyclic(out):
        return None
    n = len(out)
    colour = [1] * n
    # topological order by repeated relaxation (n small)
    for _ in range(n):
        for u, v in arcs(out):
            if colour[v] < colour[u] + 1:
                colour[v] = colour[u] + 1
    return colour


def dfs_colouring(out, root_order=None, adj_order=None):
    """Colour by depth in the DFS forest (antichain classes)."""
    parent, _, _, _ = dfs_forest(out, root_order, adj_order)
    depth = []
    for v in range(len(out)):
        d, p = 0, parent[v]
        while p >= 0:
            d += 1
            p = parent[p]
        depth.append(d)
    return depth
