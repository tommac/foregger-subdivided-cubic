#!/usr/bin/env python3
"""Exact checks for "Foregger's inequality with an exponential margin on
subdivided cubic graphs".

    python3 verify.py

Uses only the Python standard library.  Every permanent is computed exactly
(fractions.Fraction) by a dynamic programme over rows that knows nothing about
the structure of the graphs, so the identities below are checked independently
of the proof.

Checked, for the cubic bipartite graphs K_{3,3} (q=3), the cube Q_3 (q=4), a
circulant graph on 10 vertices (q=5) and the Heawood graph (q=7):
  1. the matrix A(t) is doubly stochastic for every weighting t of H;
  2. per A(t) = prod_e (1-t_e) * per Y(t), with Y_uv = t_e^2/(1-t_e);
  3. per A(t) >= 2^(4q-5)/3^(5q-4) at random interior and boundary points;
  4. equality at the uniform point of subdivided K_{3,3}: per = 128/3^11;
     strict inequality at the uniform point for q = 4, 5, 7;
  5. the support is fully indecomposable and nearly decomposable (q = 3, 4);
  6. Corollary 1a of Laurent--Schrijver applied to A itself gives only
     2^(n-1) per A >= (8/9)^(q-2) < 1.
"""
from fractions import Fraction as F
from itertools import combinations
import random

random.seed(20261125)


# ------------------------------------------------------------------ graphs
def graph(q, nbrs):
    """Edges (u, v) of a bipartite graph with sides 0..q-1, given v-lists."""
    E = [(u, v) for u in range(q) for v in nbrs(u)]
    assert len(E) == len(set(E)) == 3 * q, "not simple"
    for x in range(q):
        assert sum(1 for e in E if e[0] == x) == 3, "not cubic"
        assert sum(1 for e in E if e[1] == x) == 3, "not cubic"
    # connected
    seen, stack = {("u", 0)}, [("u", 0)]
    while stack:
        s, x = stack.pop()
        for (u, v) in E:
            for a, b in ((("u", u), ("v", v)), (("v", v), ("u", u))):
                if a == (s, x) and b not in seen:
                    seen.add(b)
                    stack.append(b)
    assert len(seen) == 2 * q, "not connected"
    return E


GRAPHS = {
    "K33": (3, graph(3, lambda u: [0, 1, 2])),
    "Q3": (4, graph(4, lambda u: [v for v in range(4) if v != u])),     # K44 minus a perfect matching
    "C10": (5, graph(5, lambda u: [u, (u + 1) % 5, (u + 3) % 5])),
    "Heawood": (7, graph(7, lambda u: [u, (u + 1) % 7, (u + 3) % 7])),  # Fano incidence graph
}


def perfect_matchings(q, E):
    out = []

    def rec(u, used, chosen):
        if u == q:
            out.append(frozenset(chosen))
            return
        for (a, b) in E:
            if a == u and b not in used:
                rec(u + 1, used | {b}, chosen + [(a, b)])
    rec(0, frozenset(), [])
    return out


# ------------------------------------------------------- the subdivision
def subdivided(q, E, t):
    """Rows: U (0..q-1) then r_e; columns: V (0..q-1) then c_e.
    Path u -- c_e -- r_e -- v with entries t_e, 1-t_e, t_e."""
    n = 4 * q
    A = [dict() for _ in range(n)]
    for k, (u, v) in enumerate(E):
        r, c = q + k, q + k
        A[u][c] = t[(u, v)]
        A[r][c] = 1 - t[(u, v)]
        A[r][v] = t[(u, v)]
    return n, A


def permanent(n, A, rows=None):
    """Exact permanent of a sparse matrix (list of dicts col -> value),
    by a dynamic programme over the rows; states are sets of used columns.
    Columns whose last row has been processed must be covered, which keeps
    the number of states small."""
    order = rows if rows is not None else list(range(n))
    last = {}
    for i, r in enumerate(order):
        for c in A[r]:
            last[c] = i
    if len(last) < n:
        return F(0)
    closing = {}
    for c, i in last.items():
        closing.setdefault(i, []).append(c)
    states = {0: F(1)}
    for i, r in enumerate(order):
        new = {}
        for mask, val in states.items():
            for c, a in A[r].items():
                if a and not (mask >> c) & 1:
                    m2 = mask | (1 << c)
                    new[m2] = new.get(m2, 0) + val * a
        need = 0
        for c in closing.get(i, []):
            need |= 1 << c
        states = {m: v for m, v in new.items() if m & need == need}
    return sum(states.values(), F(0))


def bfs_rows(n, A):
    """A row order that keeps the dynamic programme narrow."""
    cols = {}
    for r in range(n):
        for c in A[r]:
            cols.setdefault(c, []).append(r)
    order, seen = [], set()
    for start in range(n):
        if start in seen:
            continue
        seen.add(start)
        queue = [start]
        while queue:
            r = queue.pop(0)
            order.append(r)
            for c in A[r]:
                for r2 in cols[c]:
                    if r2 not in seen:
                        seen.add(r2)
                        queue.append(r2)
    return order


def per_sparse(n, A):
    return permanent(n, A, bfs_rows(n, A))


def ryser(M):
    m = len(M)
    total = F(0)
    for k in range(1, m + 1):
        for S in combinations(range(m), k):
            p = F(1)
            for row in M:
                p *= sum((row[j] for j in S), F(0))
            total += (-1) ** k * p
    return (-1) ** m * total


def weighting(q, E, PMs, boundary=False):
    """A random point of the perfect-matching polytope of H."""
    if boundary:
        w = {M: F(random.choice([0, 0, 1, 2, 3])) for M in PMs}
        if not any(w.values()):
            w[PMs[0]] = F(1)
    else:
        w = {M: F(random.randint(1, 9)) for M in PMs}
    s = sum(w.values())
    return {e: sum((w[M] for M in PMs if e in M), F(0)) / s for e in E}


def bound(q):
    return F(2) ** (4 * q - 5) / F(3) ** (5 * q - 4)


def g(k):
    return F(1) if k <= 1 else F(k - 1, k) ** (k - 1)


# ------------------------------------------------------------------ checks
def self_test():
    """The sparse permanent agrees with Ryser's formula on random matrices."""
    for trial in range(200):
        m = random.randint(1, 6)
        M = [[F(random.choice([0, 0, 1, 2, 5])) for _ in range(m)] for _ in range(m)]
        A = [{c: M[r][c] for c in range(m) if M[r][c]} for r in range(m)]
        assert per_sparse(m, A) == ryser(M), M


def main():
    self_test()
    print("sparse permanent agrees with Ryser's formula on 200 random matrices")
    for name, (q, E) in GRAPHS.items():
        PMs = perfect_matchings(q, E)
        n = 4 * q
        uniform = {e: F(1, 3) for e in E}
        pts = [uniform] + [weighting(q, E, PMs) for _ in range(3)] + \
              [weighting(q, E, PMs, boundary=True) for _ in range(2)]
        worst = None
        for t in pts:
            n, A = subdivided(q, E, t)
            for r in range(n):                                  # 1
                assert sum(A[r].values()) == 1
            for c in range(n):
                assert sum(A[r].get(c, 0) for r in range(n)) == 1
            pA = per_sparse(n, A)
            if all(0 < t[e] < 1 for e in E):                    # 2
                Y = [[F(0)] * q for _ in range(q)]
                for (u, v) in E:
                    Y[u][v] = t[(u, v)] ** 2 / (1 - t[(u, v)])
                prod = F(1)
                for e in E:
                    prod *= 1 - t[e]
                assert pA == prod * ryser(Y), name
            assert pA >= bound(q), (name, t)                    # 3
            ratio = pA / bound(q)
            worst = ratio if worst is None or ratio < worst else worst
            if t is uniform:                                    # 4
                expect = F(2, 3) ** (3 * q) * len(PMs) / F(6) ** q
                assert pA == expect
                if name == "K33":
                    assert pA == F(128, 3 ** 11) == bound(3)
                else:
                    assert pA > bound(q)
        rho_floor = F(2) ** (8 * q - 6) / F(3) ** (5 * q - 4)
        assert rho_floor == F(81, 64) * F(256, 243) ** q
        assert F(2) ** (4 * q - 1) * bound(q) == rho_floor
        print(f"{name:8s} q={q} n={n:2d} perfect matchings of H={len(PMs):3d}  "
              f"2^(n-1)*bound={float(rho_floor):.4f}  min per/bound over the points={float(worst):.4f}")

        # 6: Corollary 1a applied to A itself, columns in decreasing order of support size
        degs = sorted([3] * q + [2] * (3 * q), reverse=True)
        direct = F(1)
        for i, d in enumerate(degs, start=1):
            direct *= g(min(i, d))
        assert F(2) ** (n - 1) * direct == F(8, 9) ** (q - 2) < 1
        # the factor used for Y
        fY = F(1)
        for i in range(1, q + 1):
            fY *= g(min(i, 3))
        assert fY == F(1, 2) * F(4, 9) ** (q - 2)

    # 5: full indecomposability and near decomposability of the support
    for name in ("K33", "Q3"):
        q, E = GRAPHS[name]
        n, A = subdivided(q, E, {e: F(1, 3) for e in E})
        S = {(r, c) for r in range(n) for c in A[r]}

        def in_some_pm(S, r0, c0):
            B = [dict() for _ in range(n)]
            for (r, c) in S:
                B[r][c] = 1
            for c in list(B[r0]):
                if c != c0:
                    del B[r0][c]
            return per_sparse(n, B) > 0

        def fully_indecomposable(S):
            # n >= 2; FI iff the bipartite graph is connected and every edge
            # lies in a perfect matching (Brualdi--Ryser, Theorem 4.2.2)
            adj = {}
            for (r, c) in S:
                adj.setdefault(("r", r), set()).add(("c", c))
                adj.setdefault(("c", c), set()).add(("r", r))
            if len(adj) < 2 * n:
                return False
            seen, stack = {("r", 0)}, [("r", 0)]
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            return len(seen) == 2 * n and all(in_some_pm(S, r, c) for (r, c) in S)

        assert fully_indecomposable(S)
        for x in S:
            assert not fully_indecomposable(S - {x}), (name, x)
        print(f"{name:8s} support: {len(S)} entries = 2n+{len(S) - 2 * n}, fully indecomposable, "
              f"and removing any one entry destroys that (nearly decomposable)")

    assert F(2) ** 18 - F(3) ** 11 == 84997
    # Remark 4: per A >= prod (1-a_ij)^(1-a_ij) gives rho >= (1/2)(256/243)^q on these faces,
    # which is below 1 exactly for q <= 13; the theorem's constant is larger by 81/32.
    assert all(F(1, 2) * F(256, 243) ** q < 1 for q in range(3, 14))
    assert F(1, 2) * F(256, 243) ** 14 >= 1
    assert F(81, 64) / F(1, 2) == F(81, 32)
    for q in range(3, 8):
        assert F(2) ** (4 * q - 1) * F(2) ** (4 * q) / F(3) ** (5 * q) == F(1, 2) * F(256, 243) ** q
    print("2^18 - 3^11 = 84997 > 0; each step q -> q+1 multiplies the floor by 256/243")
    print("all checks passed")


if __name__ == "__main__":
    main()
