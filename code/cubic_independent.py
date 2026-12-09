"""Independent exact check of the cubic certificate (written from the paper's definitions).

1. Evaluates the four-size slack S(z) = sum over the six endpoint pairs of
   i^-2 + j^-2 - K2(i,j) - [K3(i,j,k)+K3(i,j,l)]/2 - (d - Z_kl)^2 + (1-3a)^2 (X_k-X_l)^2/4
   in exact rational arithmetic, with K2(a,b)=C/(a+b)^2 and
   K3(a,b,c)=(B+27Dabc/(a+b+c)^3)/(a+b+c)^2.
2. Writes the points and the values s1^2*S (s1 = second smallest size) to a file that
   harness.cpp compares with the interval enclosure of hu23_quartet.cpp.
3. Certifies P(L)=6aC+(1-L)^4[6B+27DL(5L-4)] > 0 on [0,1] by exact Bernstein subdivision.
4. Prints the singleton value U(delta_1).
Usage: python3 cubic_independent.py NPOINTS SEED OUTFILE
"""
from fractions import Fraction as F
from itertools import combinations
import random, sys
from math import comb

C, B, D, AL = F(33575, 10**5), F(14765, 10**5), F(5170, 10**5), F(2000, 10**5)

def K2(a, b):
    return C / (a + b) ** 2

def K3(a, b, c):
    s = a + b + c
    return (B + D * 27 * a * b * c / s ** 3) / s ** 2

def slack(z):
    tot = F(0)
    for p, q in combinations(range(4), 2):
        k, l = [z[r] for r in range(4) if r not in (p, q)]
        i, j = z[p], z[q]
        h = i + j
        d = 1 / i + 1 / j - 1 / h
        X = lambda s: i * K2(i, s) + j * K2(j, s) - h * K2(h, s)
        Y = i * K3(i, k, l) + j * K3(j, k, l) - h * K3(h, k, l)
        Z = (X(k) + X(l)) / 2 + 3 * Y / 2
        tot += (1 / i ** 2 + 1 / j ** 2 - K2(i, j) - (K3(i, j, k) + K3(i, j, l)) / 2
                - (d - Z) ** 2 + (1 - 3 * AL) ** 2 * (X(k) - X(l)) ** 2 / 4)
    return tot

def poly_P():
    # coefficients of P(L) in the monomial basis, degree 6
    # (1-L)^4 = sum_r (-1)^r C(4,r) L^r ; [6B + 27D L(5L-4)] = 6B - 108 D L + 135 D L^2
    c = [F(0)] * 7
    c[0] += 6 * AL * C
    inner = [6 * B, -108 * D, 135 * D]
    for r in range(5):
        a = (-1) ** r * comb(4, r)
        for t, b in enumerate(inner):
            c[r + t] += a * b
    return c

def bernstein_positive(c, lo=F(0), hi=F(1), depth=0):
    """Exact: True if polynomial sum c_k L^k is > 0 on [lo,hi] (certified by subdivision)."""
    n = len(c) - 1
    # substitute L = lo + (hi-lo) t, get coefficients in t
    w = hi - lo
    coef = [F(0)] * (n + 1)
    for k, ck in enumerate(c):
        # (lo + w t)^k
        for m in range(k + 1):
            coef[m] += ck * comb(k, m) * lo ** (k - m) * w ** m
    bern = [sum(coef[m] * F(comb(i, m), comb(n, m)) for m in range(i + 1)) for i in range(n + 1)]
    if min(bern) > 0:
        return 1, min(bern)
    assert depth < 40, "subdivision failed"
    mid = (lo + hi) / 2
    a1, m1 = bernstein_positive(c, lo, mid, depth + 1)
    a2, m2 = bernstein_positive(c, mid, hi, depth + 1)
    return a1 + a2, min(m1, m2)

if __name__ == "__main__":
    npts, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    cP = poly_P()
    leaves, mn = bernstein_positive(cP)
    print("P(L) > 0 on [0,1]: certified on", leaves, "Bernstein subintervals; min Bernstein coeff", float(mn))
    print("P(0) =", cP[0] + sum(0 for _ in []), " P(1) =", sum(cP), "=", float(sum(cP)))
    U1 = 2 - C / 4 - (B + D) / 9
    print("U(delta_1) =", U1, "=", float(U1))
    rows = []
    minval = None
    for t in range(npts):
        # random cube point x,y,z in (0,1] (dyadic, so the C++ harness reads it exactly)
        if t % 3 == 0:
            xs = [F(rng.randint(1, 2 ** 20), 2 ** 20) for _ in range(3)]
        else:  # log-uniform ratios, down to 2^-30
            xs = [F(max(1, int(2 ** 20 * 2 ** (-rng.uniform(0, 30)) * 2 ** 10)), 2 ** 30) for _ in range(3)]
        x, y, z = xs
        # sizes s0<=s1<=s2<=s3 with s0/s1=x, s1/s2=y, s2/s3=z ; normalize s1=1
        s1 = F(1); s0 = x; s2 = 1 / y; s3 = s2 / z
        val = slack([s0, s1, s2, s3])  # homogeneous of degree -2, s1=1
        rows.append((x, y, z, val))
        minval = val if minval is None or val < minval else minval
    print("random points:", npts, " minimum normalized slack:", float(minval))
    assert minval > 0
    # equal sizes
    print("slack at four equal sizes (s1=1):", float(slack([F(1)] * 4)))
    with open(out, "w") as f:
        for x, y, z, v in rows:
            f.write("%d %d %d %.17g\n" % (x * 2 ** 40, y * 2 ** 40, z * 2 ** 40, float(v)))
