"""Symbolic identity check for the interval certificate of Proposition 3.5.

hu23_quartet.cpp encloses a hand-arranged expression for z_2^2 S on boxes of the cube
(x,y,z) in [0,1]^3, where the four sizes are x, 1, 1/y, 1/(yz) (z_2 = 1 is the second
smallest size).  This script transcribes the function slack<0> of hu23_quartet.cpp line by line,
with the interval type replaced by exact arithmetic in the field Q(x,y,z) of rational functions,
and with the constants of the certificate run (100000 33575 cov 14765 5170 2000, so degree 0:
shape = divided_shape = c2, triple_shape(s) = c3 + c4 s, variance weight (1-3a)^2/4).
It then builds S from the definitions in Section 3 of the paper and checks that the two
rational functions are equal, both for each of the six endpoint pairs and in total.
Field elements are kept as quotients of polynomials in lowest terms, so a zero difference
is an identity of rational functions, not a numerical agreement.

Usage: python3 identity_check.py
Needs python-flint (tested with 0.9.0; pip install python-flint); runs in about 10 seconds.
"""
from fractions import Fraction
from itertools import combinations

import flint

_ctx = flint.fmpq_mpoly_ctx.get(("x", "y", "z"), "lex")

def _poly(c):
    return _ctx.from_dict({(0, 0, 0): flint.fmpq(c.numerator, c.denominator)}) if c else _ctx.from_dict({})

class RF:
    """Element of Q(x,y,z) as a reduced quotient of two FLINT polynomials."""
    __slots__ = ("num", "den")

    def __init__(self, num, den=None, reduce=True):
        if den is None:
            den = _poly(Fraction(1))
        if reduce and not num.is_zero():
            g = num.gcd(den)
            if not g.is_one():
                num, den = num / g, den / g
        elif num.is_zero():
            den = _poly(Fraction(1))
        self.num, self.den = num, den

    @staticmethod
    def lift(c):
        return c if isinstance(c, RF) else RF(_poly(Fraction(c)), reduce=False)

    def __add__(self, o):
        o = RF.lift(o)
        g = self.den.gcd(o.den)
        a, b = self.den / g, o.den / g
        return RF(self.num * b + o.num * a, self.den * b)

    __radd__ = __add__

    def __neg__(self):
        return RF(-self.num, self.den, reduce=False)

    def __sub__(self, o):
        return self + (-RF.lift(o))

    def __rsub__(self, o):
        return RF.lift(o) - self

    def __mul__(self, o):
        o = RF.lift(o)
        g1, g2 = self.num.gcd(o.den), o.num.gcd(self.den)
        if self.num.is_zero() or o.num.is_zero():
            return RF.lift(0)
        return RF((self.num / g1) * (o.num / g2), (self.den / g2) * (o.den / g1), reduce=False)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = RF.lift(o)
        assert not o.num.is_zero()
        return self * RF(o.den, o.num, reduce=False)

    def __rtruediv__(self, o):
        return RF.lift(o) / self

    def __pow__(self, e):
        r = RF.lift(1)
        for _ in range(e):
            r = r * self
        return r

    def is_zero(self):
        return self.num.is_zero()

    def at(self, point):
        n = self.num.subs(dict(zip(("x", "y", "z"), point)))
        d = self.den.subs(dict(zip(("x", "y", "z"), point)))
        cn, cd = n.coefficient(0) if not n.is_zero() else 0, d.coefficient(0)
        return Fraction(str(cn)) / Fraction(str(cd))

x, y, z = (RF(g, reduce=False) for g in _ctx.gens())
BACKEND = "python-flint " + flint.__version__

def K(c):
    return RF.lift(c)

def QQ(p, q=1):
    return Fraction(p, q)


c2, c3, c4, al = QQ(33575, 10**5), QQ(14765, 10**5), QQ(5170, 10**5), QQ(2000, 10**5)
one = K(1)


def T(c):
    return K(c)


def inv(a):
    return one / a


# ---- transcription of slack<0> in hu23_quartet.cpp (degree 0, cubic, covariance) ----
def shape(s):
    return T(c2)


def divided_shape(s, t):
    return T(c2)


def triple_shape(s):
    return T(c3) + T(c4) * s


def cpp_slack():
    axis = [x, y, z]
    ratio = [[None] * 4 for _ in range(4)]
    inverse = [[None] * 4 for _ in range(4)]
    share = [[None] * 4 for _ in range(4)]
    sig = [[None] * 4 for _ in range(4)]
    for a in range(4):
        ratio[a][a] = T(1)
        for b in range(a + 1, 4):
            ratio[a][b] = ratio[a][b - 1] * axis[b - 1]
    for a in range(4):
        for b in range(a + 1, 4):
            den = inv(T(1) + ratio[a][b])
            share[a][b] = ratio[a][b] * den
            share[b][a] = den
            inverse[a][b] = inverse[b][a] = ratio[1][b] * den
            sig[a][b] = sig[b][a] = T(4) * share[a][b] * den
    triple_share = [[None] * 4 for _ in range(4)]
    triple_sigma = [None] * 4
    triple_inverse = [None] * 4
    triple_price = [None] * 4
    full_share = [None] * 4
    total = T(0)
    for a in range(4):
        total = total + ratio[a][3]
    inv_total = inv(total)
    for a in range(4):
        full_share[a] = ratio[a][3] * inv_total
    for omit in range(4):
        top = 2 if omit == 3 else 3
        sum_ratios = T(0)
        for a in range(4):
            if a != omit:
                sum_ratios = sum_ratios + ratio[a][top]
        den = inv(sum_ratios)
        sigma = T(27)
        for a in range(4):
            if a != omit:
                triple_share[omit][a] = ratio[a][top] * den
                sigma = sigma * triple_share[omit][a]
        triple_sigma[omit] = sigma
        triple_inverse[omit] = ratio[1][top] * den
        triple_price[omit] = triple_shape(sigma) * triple_inverse[omit] * triple_inverse[omit]
    variance_weight = (T(1) - T(3) * T(al)) * (T(1) - T(3) * T(al)) * T(QQ(1, 4))
    terms = {}
    for a in range(4):
        for b in range(a + 1, 4):
            r = ratio[a][b]
            factor = T(1) + r * share[a][b]
            qs, qs_scaled = [None, None], [None, None]
            pos = 0
            for k in range(4):
                if k != a and k != b:
                    top = max(b, k)
                    an, bn, kn = ratio[a][top], ratio[b][top], ratio[k][top]
                    den = inv(an + bn + kn)
                    st, bt, kt = (an + bn) * den, bn * den, kn * den
                    product = (bt * st - kt * kt) * divided_shape(T(4) * st * kt, sig[b][k])
                    first = shape(sig[a][k]) * inverse[a][k]
                    second = product * inverse[b][k]
                    qs_scaled[pos] = first * inverse[a][k] + second * inverse[b][k]
                    qs[pos] = first * share[a][k] + second * r * share[b][k]
                    pos += 1
            linear = qs_scaled[0] + qs_scaled[1]
            others = [k for k in range(4) if k != a and k != b]
            k, l = others
            h = full_share[a] + full_share[b]
            rest = full_share[k] + full_share[l]
            gamma = full_share[b] * h - rest * rest
            eta = full_share[b] + rest
            sig_h = T(27) * h * full_share[k] * full_share[l]
            xi = triple_share[a][b] * (T(1) + eta + eta * eta) - eta * eta
            divided = gamma * triple_shape(triple_sigma[a]) + sig_h * xi * T(c4)
            first = triple_shape(triple_sigma[b]) * triple_inverse[b]
            second = divided * triple_inverse[a]
            third_scaled = first * triple_inverse[b] + second * triple_inverse[a]
            third = first * triple_share[b][a] + second * r * triple_share[a][b]
            linear = linear + T(3) * third_scaled
            twice_q = qs[0] + qs[1] + T(3) * third
            quadratic = twice_q * twice_q * T(QQ(1, 4))
            extra = (triple_price[k] + triple_price[l]) * T(QQ(1, 2))
            difference = qs[0] - qs[1]
            quadratic = quadratic - difference * difference * variance_weight
            terms[(a, b)] = (factor * linear - quadratic - extra
                             - (T(1) + shape(sig[a][b])) * inverse[a][b] * inverse[a][b])
    return terms


# ---- S from the definitions of Section 3 (sizes x, 1, 1/y, 1/(yz); z_2 = 1) ----
def K2(a, b):
    return T(c2) / (a + b) ** 2


def K3(a, b, l):
    s = a + b + l
    return (T(c3) + T(27) * T(c4) * a * b * l / s ** 3) / s ** 2


def definition_terms():
    sizes = [x, one, one / y, one / (y * z)]
    terms = {}
    for p, q in combinations(range(4), 2):
        h, l = [sizes[r] for r in range(4) if r not in (p, q)]
        i, j = sizes[p], sizes[q]
        d = one / i + one / j - one / (i + j)

        def X(s):
            return i * K2(i, s) + j * K2(j, s) - (i + j) * K2(i + j, s)
        Y = i * K3(i, h, l) + j * K3(j, h, l) - (i + j) * K3(i + j, h, l)
        Z = (X(h) + X(l)) / 2 + T(3) * Y / 2
        terms[(p, q)] = (one / i ** 2 + one / j ** 2 - K2(i, j) - (K3(i, j, h) + K3(i, j, l)) / 2
                         - (d - Z) ** 2 + (T(1) - T(3) * T(al)) ** 2 * (X(h) - X(l)) ** 2 / 4)
    return terms


def is_zero(f):
    return f.is_zero()


def value_at_ones(f):
    return f.at((1, 1, 1))


if __name__ == "__main__":
    print("backend:", BACKEND)
    cpp = cpp_slack()
    ref = definition_terms()
    ok = True
    for key in sorted(cpp):
        same = is_zero(cpp[key] - ref[key])
        ok = ok and same
        print("endpoint pair", key, "C++ term equals definition term:", same)
    total_cpp = sum(cpp.values(), K(0))
    total_ref = sum(ref.values(), K(0))
    same_total = is_zero(total_cpp - total_ref)
    print("sum over the six pairs equal (z_2^2 S as a rational function of x,y,z):", same_total)
    v = value_at_ones(total_cpp)
    print("value at x=y=z=1 (four equal sizes):", v, "=", float(v))
    assert ok and same_total
    print("identity verified")
