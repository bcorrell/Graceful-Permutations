#!/usr/bin/env python3
"""
bipartite.py -- the numbers quoted in the subsection "Bipartite graceful
permutations" of the computational section.

B(n) = number of bipartite graceful permutations of [n] (alpha-labelings of the
path with n vertices; both directions of the path are counted).  For n >= 2,
B(n) is twice the term a(n) of OEIS sequence A395104 (file b395104.txt,
1 <= n <= 55).

The program
  * compares 2 a(n) with the direct enumeration of enum_bip.cpp (file Bn.txt);
  * checks both inequalities of the corollary on bipartite graceful
    permutations for 2 <= n <= 55 and prints how far the bounds are from B(n);
  * prints the range of the quotient B(n) / (G(floor(n/2)) G(ceil(n/2)));
  * fits the geometric means (B(n+2)/B(n-2))^(1/4) by a linear function of
    sqrt(n) and compares them with the corresponding means of G at n/2.

usage:  python3 bipartite.py
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(fn, col=1):
    d = {}
    for line in open(os.path.join(HERE, fn)):
        p = line.split()
        if len(p) > col and p[0].isdigit():
            d[int(p[0])] = int(p[col])
    return d


A = load("b395104.txt")                      # a(n), 1 <= n <= 55
G = load("b006967.txt")                      # G(n), n <= 59
G.update(load("G_60_71_moriyama.txt"))
B = {n: (2 * A[n] if n >= 2 else 1) for n in A}
NMAX = max(B)
ok = True


def report(text, value):
    global ok
    ok &= bool(value)
    print("%-74s %s" % (text, bool(value)))


# 1. direct enumeration
Genum, Benum = load("Bn.txt", 1), load("Bn.txt", 2)
report("B(n) = 2 a(n) agrees with enum_bip for 2 <= n <= %d" % max(Benum),
       all(Benum[n] == B[n] for n in Benum if n >= 2) and Benum[1] == 1)
report("G(n) of enum_bip agrees with b006967.txt for n <= %d" % max(Genum),
       all(Genum[n] == G[n] for n in Genum))


# 2. the two bounds of the corollary
def log_first_bound(n):
    return math.log(n + 1) + sum(math.log(min(1 + math.isqrt(j), math.isqrt(n - 1 - j))) for j in range(n - 1))


def log_second_bound(n):
    return math.log(n + 1) + math.sqrt(n / 2) + math.lgamma(n // 2 + 1)


report("B(n) <= (n+1) prod min{1+[sqrt j], [sqrt(n-1-j)]} for 2 <= n <= %d" % NMAX,
       all(math.log(B[n]) <= log_first_bound(n) + 1e-9 for n in range(2, NMAX + 1)))
report("... <= (n+1) exp(sqrt(n/2)) floor(n/2)! for 2 <= n <= %d" % NMAX,
       all(log_first_bound(n) <= log_second_bound(n) + 1e-9 for n in range(2, NMAX + 1)))
print(" n   log10 B(n)   log(first bound/B(n))   log(second bound/B(n))   B(n)^(1/n)/sqrt(n/(2e))")
for n in (10, 20, 30, 40, 50, 55):
    lb = math.log(B[n])
    print("%2d   %8.2f   %12.2f   %18.2f   %18.3f"
          % (n, lb / math.log(10), log_first_bound(n) - lb, log_second_bound(n) - lb,
             math.exp(lb / n) / math.sqrt(n / (2 * math.e))))

# 3. comparison with G(floor(n/2)) G(ceil(n/2))
q = {n: B[n] / (G[n // 2] * G[(n + 1) // 2]) for n in range(2, NMAX + 1)}
for lo in (10, 20):
    r = range(lo, NMAX + 1)
    nmin, nmax = min(r, key=q.get), max(r, key=q.get)
    print("B(n)/(G(floor(n/2)) G(ceil(n/2))) for %d <= n <= %d: between %.3f (n = %d) and %.3f (n = %d)"
          % (lo, NMAX, q[nmin], nmin, q[nmax], nmax))
print("the quotient for n = 44, ..., 55:", " ".join("%.3f" % q[n] for n in range(44, NMAX + 1)))


# 4. growth of B(n)
def rho_B(n):
    return (B[n + 2] / B[n - 2]) ** 0.25


def rho_G(n):
    return (G[n + 2] / G[n - 2]) ** 0.25


def lsq(pts):
    xs = [math.sqrt(n) for n, _ in pts]
    ys = [y for _, y in pts]
    k = len(xs)
    mx, my = sum(xs) / k, sum(ys) / k
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return b, my - b * mx


pts = [(n, rho_B(n)) for n in range(20, NMAX - 1)]
b, a = lsq(pts)
res = max(abs(y - (b * math.sqrt(n) + a)) for n, y in pts)
print("least squares fit of (B(n+2)/B(n-2))^(1/4) on 20 <= n <= %d: %.4f sqrt n + %.4f, max. deviation %.4f"
      % (NMAX - 2, b, a, res))
print("for comparison 0.559/sqrt 2 = %.4f" % (0.559 / math.sqrt(2)))
res2 = max(abs(y - (0.398 * math.sqrt(n) + 0.43)) for n, y in pts)
print("max |(B(n+2)/B(n-2))^(1/4) - (0.398 sqrt n + 0.43)| on 20 <= n <= %d: %.4f" % (NMAX - 2, res2))
print("  n   (B(n+2)/B(n-2))^(1/4)   (G(n/2+2)/G(n/2-2))^(1/4)")
for n in (24, 30, 36, 42, 48, 52):
    print("%3d   %10.3f   %18.3f" % (n, rho_B(n), rho_G(n // 2)))
d = max(abs(rho_B(n) - rho_G(n // 2)) for n in range(20, NMAX - 1, 2))
print("max |rho_B(n) - rho_G(n/2)| over even n, 20 <= n <= %d: %.3f" % (NMAX - 2, d))
print("B(n), n = 1..12:", [B[n] for n in range(1, 13)])
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
