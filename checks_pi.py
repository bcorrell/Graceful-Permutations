#!/usr/bin/env python3
"""
checks_pi.py -- numerical checks for the explicit forms of the bounds.

Pi(m) = prod_{j=0}^{m-1} (1 + floor(sqrt(j))).  The paper proves

    Pi(m) <= exp(sqrt(m)) sqrt(m!)                         (lemma on Pi)

by comparing the blocks  r_i = h(i^2)/h((i-1)^2),  h(m) = Pi(m)^2/m!,  with an
integral:  log r_i <= 2(i-1)^2 log(1-1/i) + 2i - 1 <= 2 - 1/i^2.

The program checks, in floating point (logarithms),
  1. (1 + floor(sqrt(m)))^2 >= m + 1, i.e. h is non-decreasing;
  2. the two inequalities for log r_i, 2 <= i <= IMAX, and log r_i >= 2 - 3/i;
  3. Pi(m) <= exp(sqrt(m)) sqrt(m!) for 0 <= m <= MMAX, and the lower estimate
     Pi(g^2) >= (e g)^(-3/2) exp(g) sqrt((g^2)!);
  4. the second inequality of the main theorem, 2 Pi(n-1) <= exp(sqrt(n)) sqrt(n!)
     for 4 <= n <= MMAX, and G(n) <= exp(sqrt(n)) sqrt(n!) for the known values;
  5. the second inequality of the corollary on bipartite graceful permutations
     for 2 <= n <= NBIP;
  6. the corollary on the growth rates of McGill and Ollis: their values
     lambda_a (a <= 14) are at most xi(a+1) = floor((1 + sqrt(8a+1))/2).

usage:  python3 checks_pi.py [MMAX [IMAX [NBIP]]]     (defaults 1000000, 3000, 3000)
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
IMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
NBIP = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
ok = True


def report(text, value):
    global ok
    ok &= bool(value)
    print("%-78s %s" % (text, bool(value)))


# 1.
report("(1 + floor(sqrt m))^2 >= m + 1 for 0 <= m <= %d" % MMAX,
       all((1 + math.isqrt(m)) ** 2 >= m + 1 for m in range(MMAX + 1)))

# 2.
good_int = good_two = good_low = True
worst = (0.0, 0)
for i in range(2, IMAX + 1):
    logr = -sum(math.log1p(-t / (i * i)) for t in range(2 * i - 1))
    integral = 2 * (i - 1) ** 2 * math.log1p(-1 / i) + 2 * i - 1
    good_int &= logr <= integral + 1e-12
    good_two &= integral <= 2 - 1 / (i * i) + 1e-12
    good_low &= logr >= 2 - 3 / i - 1e-12
    worst = max(worst, (logr, i))
report("log r_i <= 2(i-1)^2 log(1-1/i) + 2i - 1 for 2 <= i <= %d" % IMAX, good_int)
report("2(i-1)^2 log(1-1/i) + 2i - 1 <= 2 - 1/i^2 for 2 <= i <= %d" % IMAX, good_two)
report("log r_i >= 2 - 3/i for 2 <= i <= %d" % IMAX, good_low)
print("   largest log r_i in this range: %.6f (i = %d);  r_2 = 8/3, log r_2 = %.4f"
      % (worst[0], worst[1], math.log(8 / 3)))

# 3. and 4.
logPi = [0.0] * (MMAX + 1)                 # logPi[m] = log Pi(m)
for m in range(1, MMAX + 1):
    logPi[m] = logPi[m - 1] + math.log(1 + math.isqrt(m - 1))
slack = [math.sqrt(m) + 0.5 * math.lgamma(m + 1) - logPi[m] for m in range(MMAX + 1)]
report("Pi(m) <= exp(sqrt m) sqrt(m!) for 0 <= m <= %d" % MMAX, min(slack) >= -1e-9)
m0 = min(range(1, MMAX + 1), key=lambda m: slack[m] / math.sqrt(m))
print("   smallest value of log(exp(sqrt m) sqrt(m!)/Pi(m))/sqrt(m) for m >= 1: %.4f (m = %d)"
      % (slack[m0] / math.sqrt(m0), m0))
gmax = math.isqrt(MMAX)
report("Pi(g^2) >= (e g)^(-3/2) exp(g) sqrt((g^2)!) for 1 <= g <= %d" % gmax,
       all(logPi[g * g] >= -1.5 * (1 + math.log(g)) + g + 0.5 * math.lgamma(g * g + 1) - 1e-9
           for g in range(1, gmax + 1)))
report("2 Pi(n-1) <= exp(sqrt n) sqrt(n!) for 4 <= n <= %d" % MMAX,
       all(math.log(2) + logPi[n - 1] <= math.sqrt(n) + 0.5 * math.lgamma(n + 1) + 1e-9
           for n in range(4, MMAX + 1)))
G = {}
for fn in ("b006967.txt", "G_60_71_moriyama.txt"):
    for line in open(os.path.join(HERE, fn)):
        p = line.split()
        if len(p) == 2 and p[0].isdigit():
            G[int(p[0])] = int(p[1])
report("G(n) <= exp(sqrt n) sqrt(n!) for 1 <= n <= %d" % max(G),
       all(math.log(G[n]) <= math.sqrt(n) + 0.5 * math.lgamma(n + 1) for n in range(1, max(G) + 1)))
print("   G(1), G(2), G(3) = %d, %d, %d;  exp(sqrt n) sqrt(n!) = %.2f, %.2f, %.2f"
      % (G[1], G[2], G[3], math.e, math.exp(math.sqrt(2)) * math.sqrt(2), math.exp(math.sqrt(3)) * math.sqrt(6)))
print("   log of the three bounds for n = 59: 2Pi(n-1): %.2f;  exp(sqrt n) sqrt(n!): %.2f;  exp(2 sqrt n) sqrt(n!): %.2f;"
      "  log G(59) = %.2f" % (math.log(2) + logPi[58], math.sqrt(59) + 0.5 * math.lgamma(60),
                              2 * math.sqrt(59) + 0.5 * math.lgamma(60), math.log(G[59])))

# 5.
good = True
for n in range(2, NBIP + 1):
    first = sum(math.log(min(1 + math.isqrt(j), math.isqrt(n - 1 - j))) for j in range(n - 1))
    good &= first <= math.sqrt(n / 2) + math.lgamma(n // 2 + 1) + 1e-9
report("prod min{1+[sqrt j], [sqrt(n-1-j)]} <= exp(sqrt(n/2)) floor(n/2)! for 2 <= n <= %d" % NBIP, good)

# 6.  Table 1 of McGill and Ollis (Discrete Math. 342 (2019) 793-799): a, lambda_a
MO = {1: 1.395, 2: 1.700, 3: 1.927, 4: 2.119, 5: 2.301, 6: 2.463, 7: 2.613, 8: 2.753, 9: 2.885,
      10: 3.011, 11: 3.130, 12: 3.245, 13: 3.355, 14: 3.461}


def xi(d):
    g = 1
    while (g + 1) * g // 2 <= d - 1:
        g += 1
    return g


report("xi(d) = floor((1 + sqrt(8d-7))/2) for 1 <= d <= 100000",
       all(xi(d) == (1 + math.isqrt(8 * d - 7)) // 2 for d in range(1, 100001)))
report("lambda_a <= xi(a+1) = floor((1 + sqrt(8a+1))/2) for 1 <= a <= 14",
       all(MO[a] <= xi(a + 1) == (1 + math.isqrt(8 * a + 1)) // 2 for a in MO))
print("   a, lambda_a, xi(a+1):", "  ".join("%d: %.3f, %d" % (a, MO[a], xi(a + 1)) for a in (1, 2, 5, 9, 14)))
print("   lambda_a / sqrt(a) for a = 1, 4, 9, 14: " + ", ".join("%.3f" % (MO[a] / math.sqrt(a)) for a in (1, 4, 9, 14)))
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
