#!/usr/bin/env python3
"""Numerical analysis of G(n) (OEIS A006967, n <= 59) and of the relaxed
count N(m) (file N_60.txt produced by relaxed_dp)."""
import math
from fractions import Fraction
import os
HERE = os.path.dirname(os.path.abspath(__file__))

G = {}
for line in open(os.path.join(HERE, "b006967.txt")):
    i, v = line.split()
    G[int(i)] = int(v)
N = {0: 1}
cstar = {}
for line in open(os.path.join(HERE, "N_60.txt")):
    k, v, c, s = line.split()
    N[int(k)] = int(v)
    cstar[int(k)] = int(c)


def isqrt(j):
    return math.isqrt(j)


def Pi(m):
    """prod_{j=0}^{m-1} (1 + floor(sqrt(j)))"""
    p = 1
    for j in range(m):
        p *= 1 + isqrt(j)
    return p


print("check c*(k) = 1 + floor(sqrt(k-1)) for k <= 60:",
      all(cstar[k] == 1 + isqrt(k - 1) for k in cstar))
print("check N(m) <= Pi(m):", all(N[m] <= Pi(m) for m in N))
print("check G(n) <= 2 N(n-1) for 2 <= n <= 59:", all(G[n] <= 2 * N[n - 1] for n in range(2, 60)))
print("check G(n) <= 2 Pi(n-1) for 2 <= n <= 59:", all(G[n] <= 2 * Pi(n - 1) for n in range(2, 60)))
print("check G(n) <= exp(2 sqrt n) sqrt(n!):",
      all(math.log(G[n]) <= 2 * math.sqrt(n) + 0.5 * math.lgamma(n + 1) for n in range(1, 60)))

print()
print(" n   log G(n)   log 2N(n-1)  log 2Pi(n-1)  log(2N/G)  log(2N/G)/sqrt(n)  0.5*log n!+2sqrt n")
for n in range(4, 60, 5):
    lg = math.log(G[n])
    ln = math.log(2 * N[n - 1])
    lp = math.log(2 * Pi(n - 1))
    print(f"{n:3d} {lg:10.3f} {ln:12.3f} {lp:12.3f} {ln - lg:10.3f} {(ln - lg) / math.sqrt(n):12.4f} "
          f"{0.5 * math.lgamma(n + 1) + 2 * math.sqrt(n):14.3f}")

# growth ratios, smoothed over a window of 4 (period-4 oscillation)
print()
print("smoothed ratio rho(n) = (G(n+2)/G(n-2))^(1/4)  and  N(n+1)/N(n-3) analog")
rows = []
for n in range(6, 58):
    rho = (G[n + 2] / G[n - 2]) ** 0.25
    rows.append((n, rho))
# least squares fit rho = alpha*sqrt(n) + beta on n in [20,57]


def fit(pts, f):
    xs = [f(n) for n, _ in pts]
    ys = [y for _, y in pts]
    m = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    a = (m * sxy - sx * sy) / (m * sxx - sx * sx)
    b = (sy - a * sx) / m
    res = max(abs(a * x + b - y) for x, y in zip(xs, ys))
    rms = math.sqrt(sum((a * x + b - y) ** 2 for x, y in zip(xs, ys)) / m)
    return a, b, res, rms


pts = [(n, r) for n, r in rows if n >= 20]
for name, f in [("sqrt(n)", math.sqrt), ("log(n)", math.log), ("n", float), ("-1/n", lambda n: -1.0 / n),
                ("-1/sqrt(n)", lambda n: -1.0 / math.sqrt(n))]:
    a, b, res, rms = fit(pts, f)
    print(f"fit rho(n) ~ a*{name:10s}+b on 20<=n<=57: a={a:8.4f} b={b:8.4f} max|res|={res:.4f} rms={rms:.4f}")

print()
print("  n   rho(n)   0.5574*sqrt(n)+0.4687?  (fit shown above)   1+sqrt(n-1)")
a, b, _, _ = fit(pts, math.sqrt)
for n, r in rows:
    if n % 4 == 2 or n >= 54:
        print(f"{n:3d} {r:8.4f} {a * math.sqrt(n) + b:8.4f} {1 + math.sqrt(n - 1):8.4f}")

# ratios of N
print()
print("ratios r_N(m) = N(m)/N(m-1) and fits")
ptsN = [(m, N[m] / N[m - 1]) for m in range(20, 61)]
for name, f in [("sqrt(m)", math.sqrt), ("log(m)", math.log), ("-1/sqrt(m)", lambda n: -1.0 / math.sqrt(n))]:
    a2, b2, res, rms = fit(ptsN, f)
    print(f"fit r_N(m) ~ a*{name:10s}+b on 20<=m<=60: a={a2:8.4f} b={b2:8.4f} max|res|={res:.5f} rms={rms:.5f}")
a2, b2, _, _ = fit(ptsN, math.sqrt)
for m in range(10, 61, 5):
    print(f"{m:3d} {N[m] / N[m - 1]:8.4f} {a2 * math.sqrt(m) + b2:8.4f}  max ext = {1 + isqrt(m - 1)}")

# local exponent of the ratio differences
print()
print("log-log slope of rho between n=22 and n=54:",
      math.log(dict(rows)[54] / dict(rows)[22]) / math.log(54 / 22))
print("log-log slope of r_N between m=20 and m=60:",
      math.log((N[60] / N[59]) / (N[20] / N[19])) / math.log(60 / 20))
