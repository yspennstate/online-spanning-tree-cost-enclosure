"""Numerical constants quoted in the paper (floating point, double precision).

(a) gap(b,u) = (8/9) (sqrt(b) - u^{3/4} b^2/4)^2 / (b - b^2/2): the lower bound for
    liminf n (C_n^P - C_n^R) obtained with the weight w(t)=sqrt(min(t,b)) and
    limsup C_n^P <= u (Theorem 1.3(b)).  At b=1/5 this is (80/81)(1 - u^{3/4}/(20 sqrt 5))^2.
    With u = 1.89585091 (Theorem 1.2), and with the unconditional u = 4 (Lemma 2.3).
(b) The singleton value v of the cubic potential and the constant kappa of Theorem 1.1.
(c) The constant in C_n^P - C_n^R <= 27 (log(2n)/n)^{1/4} (Theorem 1.3(c)).
"""
import math
from fractions import Fraction as F


def gap(b, u):
    return (8 / 9) * (math.sqrt(b) - u ** 0.75 * b * b / 4) ** 2 / (b - b * b / 2)


for u in (1.89585091, 4.0):
    print("u = %s:" % u)
    print("  gap(1/5, u) =", gap(0.2, u))
    print("  closed form (80/81)(1-u^(3/4)/(20 sqrt5))^2 =", 80 / 81 * (1 - u ** 0.75 / (20 * math.sqrt(5))) ** 2)
    best = max((gap(b / 10000, u), b / 10000) for b in range(1, 10000))
    print("  max over b of gap(b, u) = %.6f at b = %.4f" % best)

C, B, D = F(33575, 10**5), F(14765, 10**5), F(5170, 10**5)
print("v = 2 - c2/4 - (c3+c4)/9 =", 2 - C / 4 - (B + D) / 9, float(2 - C / 4 - (B + D) / 9))
kappa = F(9, 8) * (C + 3 * (B + D))
print("kappa = 9(c2+3c3+3c4)/8 =", kappa, float(kappa))

# (c) With v_n=log(2n)/n, L=v_n^{-1/4}, theta=v_n^{1/4}, the proof gives the bound
#     4(2 theta + 4/L) + L^2 v_n (1/theta + 2(log n)/3) + L^2/(4n),
#     whose ratio to v_n^{1/4} equals 25 + (2/3) v_n^{1/4} log n + v_n^{-3/4}/(4n).
def gapbound(n):
    v = math.log(2 * n) / n
    L = v ** -0.25; th = v ** 0.25
    return 4 * (2 * th + 4 / L) + L * L * v * (1 / th + 2 * math.log(n) / 3) + L * L / (4 * n)


def ratio_closed(n):
    v = math.log(2 * n) / n
    return 25 + (2 / 3) * v ** 0.25 * math.log(n) + v ** -0.75 / (4 * n)


print("max |ratio - closed form| for 2 <= n < 10^4: %.1e"
      % max(abs(gapbound(n) / (math.log(2 * n) / n) ** 0.25 - ratio_closed(n)) for n in range(2, 10**4)))
# For n >= 200 both variable terms decrease: v_n^{-3/4}/(4n) = n^{-1/4}(log 2n)^{-3/4}/4 always does,
# and the log-derivative of log(n) (log(2n)/n)^{1/4} is (1/n)(1/log n + 1/(4 log 2n) - 1/4),
# whose bracket is decreasing in n and negative at n = 200.
print("1/log n + 1/(4 log 2n) - 1/4 at n = 200: %.4f" % (1 / math.log(200) + 1 / (4 * math.log(400)) - 0.25))
worst = max((ratio_closed(n), n) for n in range(2, 201))
print("max over 2 <= n <= 200 of (proof bound)/(log(2n)/n)^(1/4) = %.4f at n = %d" % worst)
print("value at n = 200: %.4f, at n = 10^5: %.4f" % (ratio_closed(200), ratio_closed(10**5)))
