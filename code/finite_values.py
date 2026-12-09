"""Exact small-n optima in both models, and the explicit finite bounds of the paper.

Poisson model: positive-root recursion C(pi) = (1/2) sum_e [C(pi) - C(pi+e)]_+^2 over integer
partitions (Aldous-Angel-Berestycki, Theorem 3), solved by bisection in double precision.
Random order: deletion-contraction on contracted multigraphs,
V(G) = (1/m) sum_e int_0^1 min(V(G-e), z + V(G/e)) dz, V(single vertex)=0, V(disconnected)=inf.
Also prints the finite lower bound of Theorem 1.1, the finite gap bound of Theorem 1.3, and
checks lower bound <= C_n^P.
Usage: python3 finite_values.py NMAX_POISSON NMAX_RANDOM
"""
import sys, math
from functools import lru_cache
from itertools import permutations

@lru_cache(maxsize=None)
def CP(parts):
    parts = tuple(sorted(parts))
    if len(parts) == 1:
        return 0.0
    succ = []  # (multiplicity, value)
    k = len(parts)
    for a in range(k):
        for b in range(a + 1, k):
            rest = list(parts[:a] + parts[a+1:b] + parts[b+1:]) + [parts[a] + parts[b]]
            succ.append((parts[a] * parts[b], CP(tuple(sorted(rest)))))
    g = lambda z: 0.5 * sum(m * max(z - v, 0.0) ** 2 for m, v in succ) - z
    lo = max(v for _, v in succ) + 1e-300  # g(lo) <= 0 ... find root above all successors region
    lo = 0.0
    hi = 1.0
    while g(hi) <= 0:
        hi *= 2
    # g convex, g(0)=0, g<0 just above 0; bisection for the positive root on (small, hi)
    lo = hi
    while g(lo) > 0:
        lo /= 2
        if lo < 1e-300:
            raise RuntimeError
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

def canon(n, mult):
    """canonical form of a multigraph on n vertices given as dict {(i,j): m}"""
    best = None
    for p in permutations(range(n)):
        key = tuple(sorted((min(p[i], p[j]), max(p[i], p[j]), m) for (i, j), m in mult.items()))
        if best is None or key < best:
            best = key
    return (n, best)

def connected(n, edges):
    adj = {v: set() for v in range(n)}
    for (i, j, m) in edges:
        adj[i].add(j); adj[j].add(i)
    seen = {0}; st = [0]
    while st:
        v = st.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w); st.append(w)
    return len(seen) == n

@lru_cache(maxsize=None)
def VR(state):
    n, edges = state
    if n == 1:
        return 0.0
    if not connected(n, edges):
        return math.inf
    m = sum(e[2] for e in edges)
    tot = 0.0
    for idx, (i, j, mu) in enumerate(edges):
        # deletion of one copy
        dl = list(edges)
        if mu == 1:
            dl.pop(idx)
        else:
            dl[idx] = (i, j, mu - 1)
        D = VR(canon(n, {(a, b): c for a, b, c in dl}))
        # contraction: merge j into i, drop loops
        mp = {}
        for (a, b, c) in edges:
            a2 = i if a == j else a
            b2 = i if b == j else b
            if a2 == b2:
                continue
            # relabel vertices > j down by one
            a3 = a2 - (a2 > j); b3 = b2 - (b2 > j)
            key = (min(a3, b3), max(a3, b3))
            mp[key] = mp.get(key, 0) + c
        A = VR(canon(n - 1, mp))
        if D <= A:
            val = D
        elif D >= A + 1:
            val = A + 0.5
        else:
            val = D - (D - A) ** 2 / 2
        tot += mu * val
    return tot / m

def lower_bound(n):
    C, B, Dk = 0.33575, 0.14765, 0.05170
    v = 151513 / 80000
    b = 9 * (C + 3 * (B + Dk)) / 8
    y = math.sqrt(v) * (1 - 1 / n) - (b / n) * math.log((n * math.sqrt(v) + b) / (math.sqrt(v) + b))
    return y * y

def gap_bound(n):
    M = n * (n - 1) // 2
    # F(x) = (int_0^x sqrt(1-e^{-s}) ds)^2, Simpson
    x = max(n - 5, 0) / M
    N = 2000
    s = 0.0
    for q in range(N + 1):
        t = x * q / N
        w = 1 if q in (0, N) else (4 if q % 2 else 2)
        s += w * math.sqrt(1 - math.exp(-t))
    g = s * x / (3 * N)
    return (n - 1) * math.exp(-2 * M) + M / 2 * g * g

if __name__ == "__main__":
    nP, nR = int(sys.argv[1]), int(sys.argv[2])
    print("n  C_n^P  finite_lower_bound(Thm1.1)  C_n^R  C_n^P-C_n^R  gap_lower_bound(Thm1.3)")
    for n in range(2, nP + 1):
        cp = CP(tuple([1] * n))
        lb = lower_bound(n)
        assert lb <= cp, (n, lb, cp)
        if n <= nR:
            st = canon(n, {(i, j): 1 for i in range(n) for j in range(i + 1, n)})
            cr = VR(st)
            assert cr < cp
            print("%2d %.11f %.11f %.11f %.11f %.3e" % (n, cp, lb, cr, cp - cr, gap_bound(n)))
        else:
            print("%2d %.11f %.11f" % (n, cp, lb))
