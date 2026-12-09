"""Least-squares extrapolation of the exact values C_n^P (output of cp_exact.cpp).

Fits C_n^P ~ c + (correction terms) on windows n0 <= n <= nmax and prints the fitted c.
This is numerical evidence only; it plays no role in any proof.
Usage: python3 cp_extrapolate.py data/cp_exact.txt
"""
import math
import sys
from fractions import Fraction


def lstsq(rows, rhs):
    """Solve the normal equations exactly in rational arithmetic (inputs are floats)."""
    m = len(rows[0])
    A = [[Fraction(0)] * m for _ in range(m)]
    b = [Fraction(0)] * m
    for r, v in zip(rows, rhs):
        fr = [Fraction(t) for t in r]
        fv = Fraction(v)
        for i in range(m):
            b[i] += fr[i] * fv
            for j in range(m):
                A[i][j] += fr[i] * fr[j]
    for col in range(m):  # Gaussian elimination, exact
        piv = next(r for r in range(col, m) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col] / A[col][col]
                A[r] = [a - f * c for a, c in zip(A[r], A[col])]
                b[r] -= f * b[col]
    return [float(b[i] / A[i][i]) for i in range(m)]


MODELS = {
    "c+a/n+b/n^2": lambda n: [1, 1 / n, 1 / n ** 2],
    "c+a/n+b/n^2+d/n^3": lambda n: [1, 1 / n, 1 / n ** 2, 1 / n ** 3],
    "c+a log(n)/n+b/n+d/n^2": lambda n: [1, math.log(n) / n, 1 / n, 1 / n ** 2],
    "c+a n^(-2/3)+b/n+d/n^2": lambda n: [1, n ** (-2 / 3), 1 / n, 1 / n ** 2],
    "c+a n^(-1/2)+b/n+d/n^2": lambda n: [1, n ** -0.5, 1 / n, 1 / n ** 2],
}

if __name__ == "__main__":
    vals = {}
    for line in open(sys.argv[1]):
        n, v = line.split()
        vals[int(n)] = float(v)
    nmax = max(vals)
    print("n_max =", nmax, " C_nmax^P =", vals[nmax])
    print("decreasing for 4 <= n <= nmax:", all(vals[n + 1] < vals[n] for n in range(4, nmax)))
    allc = []
    for name, f in MODELS.items():
        out = []
        for n0 in (34, 40, 46, 52, 58, 64):
            ns = [n for n in sorted(vals) if n >= n0]
            c = lstsq([f(n) for n in ns], [vals[n] for n in ns])[0]
            out.append(c)
            allc.append(c)
        print("%-26s" % name, " ".join("n>=%d: %.6f" % (n0, c) for n0, c in zip((34, 40, 46, 52, 58, 64), out)))
    print("range of fitted limits: [%.6f, %.6f]" % (min(allc), max(allc)))
