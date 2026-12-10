#!/usr/bin/env python3
"""Recomputes the numbers quoted in the section "Computations and open
problems" (and in the introduction) of the paper from the data files of this
folder: Tables 2 and 3, the fits of the quotients, the comparison with the
data of Moriyama and with Table 1 of McGill and Ollis.  No input; see
README.md for the origin of each data file.  (This file was called
section6.py in earlier versions of the repository.)

The numbers for bipartite graceful permutations are in bipartite.py, those
for the explicit bounds in checks_pi.py, and the statements about a prescribed
first entry are checked by transfer.py and first_entry_2.py."""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def load(fn, col=1, conv=int):
    d = {}
    for line in open(os.path.join(HERE, fn)):
        p = line.split()
        if len(p) > col:
            try:
                d[int(p[0])] = conv(p[col])
            except ValueError:
                pass
    return d


G = load("b006967.txt")                       # n <= 59 (OEIS A006967)
G.update(load("G_60_71_moriyama.txt"))        # 60 <= n <= 71 (Moriyama)
N = load("N_60.txt"); N[0] = 1                # admissible sequences
NA = load("Nacyc_0.txt", conv=float); NA[0] = 1.0   # ... without cycles (m <= 44)
Gx = {}
for line in open(os.path.join(HERE, "Gnx_moriyama.txt")):
    p = line.split()
    for x, v in enumerate(p[1:], start=1):
        Gx[(int(p[0]), x)] = int(v)

# Table 1 of McGill and Ollis, Discrete Math. 342 (2019) 793-799: for the first
# entry a (labels 0, ..., n-1) the growth rate lambda and the number m of
# vertices of their digraph of types.  First entry a there is x = a + 1 here.
MO_LAMBDA = {1: 1.395, 2: 1.700, 3: 1.927, 4: 2.119, 5: 2.301, 6: 2.463, 7: 2.613, 8: 2.753, 9: 2.885,
             10: 3.011, 11: 3.130, 12: 3.245, 13: 3.355, 14: 3.461}
MO_M = {1: 10, 2: 36, 3: 120, 4: 348, 5: 922, 6: 2354, 7: 5686, 8: 13142, 9: 29268, 10: 63576,
        11: 134374, 12: 277432, 13: 560672, 14: 1109978}


def Pi(m):
    return math.prod(1 + math.isqrt(j) for j in range(m))


def sci(v):
    e = int(math.floor(math.log10(v)))
    return f"{v / 10 ** e:.3f}e{e}"


print("== Theorem 1 on the data ==")
print("G(n) <= 2N(n-1) for 2 <= n <= 61:", all(G[n] <= 2 * N[n - 1] for n in range(2, 62)))
print("G(n) <= 2Pi(n-1) for 2 <= n <= 71:", all(G[n] <= 2 * Pi(n - 1) for n in range(2, 72)))
print("G(n) <= exp(sqrt n) sqrt(n!) for 1 <= n <= 71:",
      all(math.log(G[n]) <= math.sqrt(n) + 0.5 * math.lgamma(n + 1) for n in range(1, 72)))
print("N(m), m = 1..16:", [N[m] for m in range(1, 17)])
print("N(60) =", N[60], " Pi(m), m = 1..10:", [Pi(m) for m in range(1, 11)])

print("\n== Table 2 (G(n) and the two bounds) ==")
for n in (10, 20, 30, 40, 50, 59):
    print(f"n={n:2d}  G={sci(G[n])}  2N(n-1)={sci(2 * N[n - 1])}  2Pi(n-1)={sci(2 * Pi(n - 1))}"
          f"  log(2N/G)={math.log(2 * N[n - 1] / G[n]):.2f}")
print(f"2N(9)/G(10) = {2 * N[9] / G[10]:.2f},  2N(58)/G(59) = {2 * N[58] / G[59]:.0f},  log G(59) = {math.log(G[59]):.2f}")

print("\n== quotients (figure and text) ==")
dev = max(abs(N[m] / N[m - 1] - (0.559 * math.sqrt(m) + 0.931)) for m in range(20, 61))
print(f"max |N(m)/N(m-1) - (0.559 sqrt m + 0.931)|, 20 <= m <= 60: {dev:.5f}")
print("N(m)/N(m-1) > (1 + floor(sqrt(m-1)))/2 for 2 <= m <= 60:",
      all(2 * N[m] > (1 + math.isqrt(m - 1)) * N[m - 1] for m in range(2, 61)))


def lsq(pts):
    xs = [math.sqrt(n) for n, _ in pts]; ys = [y for _, y in pts]
    k = len(xs); mx = sum(xs) / k; my = sum(ys) / k
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return b, my - b * mx


def rho(n):
    return (G[n + 2] / G[n - 2]) ** 0.25


def fit(n):
    return 0.559 * math.sqrt(n) + 0.451


b, a = lsq([(n, rho(n)) for n in range(20, 58)])
print(f"least squares fit of rho(n) on 20 <= n <= 57 (uses G(n), n <= 59): {b:.4f} sqrt n + {a:.4f}")
b, a = lsq([(m, N[m] / N[m - 1]) for m in range(20, 61)])
print(f"least squares fit of N(m)/N(m-1) on 20 <= m <= 60: {b:.4f} sqrt m + {a:.4f}")
for lo, hi in ((20, 57), (58, 69), (20, 69)):
    print(f"max |rho(n) - (0.559 sqrt n + 0.451)|, {lo} <= n <= {hi}: "
          f"{max(abs(rho(n) - fit(n)) for n in range(lo, hi + 1)):.4f}")
print("rho(30), rho(40), rho(50), rho(57), rho(69):",
      " ".join(f"{rho(n):.3f}" for n in (30, 40, 50, 57, 69)))
q = {n: G[n + 1] / G[n] for n in range(1, 71)}
print("quotients G(n+1)/G(n) for 10 <= n <= 39: min %.2f, max %.2f" %
      (min(q[n] for n in range(10, 40)), max(q[n] for n in range(10, 40))))
print("quotients exceeding 5:", [(n, round(q[n], 2)) for n in q if q[n] > 5])
print(f"N(60)^(1/60)/sqrt(60/e) = {math.exp(math.log(N[60]) / 60) / math.sqrt(60 / math.e):.3f}")
print(f"G(71)^(1/71)/sqrt(71/e) = {math.exp(math.log(G[71]) / 71) / math.sqrt(71 / math.e):.3f}")

print("\n== sequences without cycles ==")
M0 = max(NA)
print(f"N°(m) for m <= {M0};  m = 1..10:", [round(NA[m]) for m in range(1, 11)])
print("G(n) <= 2N°(n-1) <= 2N(n-1) for 2 <= n <= %d:" % (M0 + 1),
      all(G[n] <= 2 * NA[n - 1] * (1 + 1e-12) and NA[n - 1] <= N[n - 1] * (1 + 1e-12) for n in range(2, M0 + 2)))
print("N(m)/N°(m) for m = 9, 19, 29, 39, 44:", " ".join(f"{N[m] / NA[m]:.2f}" for m in (9, 19, 29, 39, 44)))
dev = max(abs(NA[m] / NA[m - 1] - (0.559 * math.sqrt(m) + 0.862)) for m in range(26, M0 + 1))
print(f"max |N°(m)/N°(m-1) - (0.559 sqrt m + 0.862)|, 26 <= m <= {M0}: {dev:.4f}")

print("\n== Table 3 (prescribed first entry) ==")


def xi(x):
    g = 1
    while (g + 1) * g // 2 <= x - 1:
        g += 1
    return g


print(" x  xi  gamma_x   gamma°_x  G(n;x)-rate  [MO]    classes(N_x)  classes(N°_x)  m of [MO]")
conf_plain, conf_dec = {}, {}
g_acyc = {}
for x in range(1, 17):
    Nx = load(f"Nx_{x}.txt")
    Ax = load(f"Nacyc_{x}.txt", conv=float)
    sx = load(f"Nx_{x}.txt", col=3)
    sa = load(f"Nacyc_{x}.txt", col=3)
    m1, m2 = max(Nx), max(Ax)
    g1 = (Nx[m1] / Nx[m1 - 8]) ** 0.125
    g2 = (Ax[m2] / Ax[m2 - 8]) ** 0.125
    g3 = (Gx[(71, x)] / Gx[(63, x)]) ** 0.125
    g_acyc[x] = g2
    conf_plain[x] = (sx[m1 - 1], sx[m1])
    conf_dec[x] = (sa[m2 - 1], sa[m2])
    mo = "%.3f" % MO_LAMBDA[x - 1] if x - 1 in MO_LAMBDA else ("1" if x == 1 else "-")
    mom = MO_M.get(x - 1, "-")
    print(f"{x:2d}  {xi(x)}   {g1:.4f}    {g2:.4f}    {g3:.4f}     {mo:6s}  {sx[m1]:8d} {sa[m2]:12d}     {mom}")
print("number of classes (mu, nu) of N_x at the two largest m equal, x <= 16:",
      all(conf_plain[x][0] == conf_plain[x][1] for x in range(1, 17)),
      " values for x = 2..7:", [conf_plain[x][1] for x in range(2, 8)])
print("number of classes of N°_x at m = 61 and m = 62 equal, x <= 15:",
      all(conf_dec[x][0] == conf_dec[x][1] for x in range(1, 16)),
      " values for x = 2..7:", [conf_dec[x][1] for x in range(2, 8)])
print("twice this number = m of [MO, Table 1] for 2 <= x <= 15:",
      all(2 * conf_dec[x][1] == MO_M[x - 1] for x in range(2, 16)))
print("|gamma°_x - lambda_{x-1}| for 2 <= x <= 15: max %.4f;  differences above 0.0005 at x ="
      % max(abs(g_acyc[x] - MO_LAMBDA[x - 1]) for x in range(2, 16)),
      [x for x in range(2, 16) if abs(g_acyc[x] - MO_LAMBDA[x - 1]) > 0.0005])
print("gamma°_3, gamma°_5 = %.5f, %.5f" % (g_acyc[3], g_acyc[5]))
print("lambda_{x-1} <= xi(x) for 2 <= x <= 15:", all(MO_LAMBDA[x - 1] <= xi(x) for x in range(2, 16)))
N2 = load("Nx_2.txt")
print("N_2(m) = N_2(m-1) + N_2(m-3) for 4 <= m <= 74:", all(N2[m] == N2[m - 1] + N2[m - 3] for m in range(4, 75)))
print("G(n;x) <= N°_x(n-1) for x <= 16, max(5,x) <= n <= 63:",
      all(Gx[(n, x)] <= load(f"Nacyc_{x}.txt", conv=float)[n - 1] * (1 + 1e-9)
          for x in range(1, 17) for n in range(max(5, x), 64)))
print("difference of the two growth-rate estimates and spread of N°_x(n-1)/G(n;x) over 41 <= n <= 63:")
for x in range(2, 17):
    Ax = load(f"Nacyc_{x}.txt", conv=float)
    d = (Gx[(71, x)] / Gx[(63, x)]) ** 0.125 - (Ax[62] / Ax[54]) ** 0.125
    qs = [Ax[n - 1] / Gx[(n, x)] for n in range(41, 64)]
    print(f"   x={x:2d}: difference {d:+.1e};  quotient between {min(qs):.4f} and {max(qs):.4f}"
          f" (relative spread {(max(qs) - min(qs)) / min(qs):.1e})")
print("G(k;2) = 2G(k-3;2) + G(k-4;2) for 9 <= k <= 71:",
      all(Gx[(k, 2)] == 2 * Gx[(k - 3, 2)] + Gx[(k - 4, 2)] for k in range(9, 72)))
import acyc_dp
A2, _ = acyc_dp.run(2, 90)
print("N°_2(k) = 2N°_2(k-3) + N°_2(k-4) for 4 <= k <= 90:",
      all(A2[k] == 2 * A2[k - 3] + A2[k - 4] for k in range(4, 91)))
lo, hi = 1.0, 2.0
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if mid ** 4 < 2 * mid + 1 else (lo, mid)
print(f"positive root of t^4 = 2t + 1: {lo:.6f};  real root of t^3 = t^2 + 1: ", end="")
lo, hi = 1.0, 2.0
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if mid ** 3 < mid * mid + 1 else (lo, mid)
print(f"{lo:.6f}")
own = [tuple(int(t) for t in line.split()) for line in open(os.path.join(HERE, "Gnx.txt")) if len(line.split()) == 3]
print(f"own enumeration (Gnx.txt, {len(own)} values) agrees with Gnx_moriyama.txt:",
      all(Gx[(n, x)] == v for n, x, v in own))
own2 = [tuple(int(t) for t in line.split()) for line in open(os.path.join(HERE, "Bnx.txt"))
        if len(line.split()) == 4 and line.split()[0].isdigit()]
both = [(n, x, g) for n, x, g, b in own2 if (n, x) in Gx]
print(f"own enumeration (Bnx.txt, {len(both)} values with n >= 5) agrees with Gnx_moriyama.txt:",
      all(Gx[(n, x)] == g for n, x, g in both))
top = {}
for n, x, v in own + [(n, x, g) for n, x, g, b in own2]:
    top[x] = max(top.get(x, 0), n)
print("largest n with a directly enumerated value of G(n;x):", dict(sorted(top.items())))
