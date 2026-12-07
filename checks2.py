#!/usr/bin/env python3
"""Further exhaustive checks.

1. End entries of graceful permutations (n <= NMAX):
       |pi_1 - pi_n| <= n/2,   (n+3)/2 <= pi_1 + pi_n <= (3n+1)/2.
2. Bipartite graceful permutations: end relation and the bound
       e_j^2 <= n-1-j   =>   B(n) <= (n+1) prod_j min(1+isqrt(j), isqrt(n-1-j)).
3. For every graceful permutation and every prefix length j, the number of
   extensions respecting the two end-vertex capacities obeys all inequalities
   of the paper.
4. Additive permutations (A002047) by backtracking, the triangular block
   construction, and N(g^2) >= prod_{t<g} Z_t.
5. The canonical sequence (cyclic shifts in each block) has exactly
   1 + isqrt(j) extensions for every j.
"""
import sys
from math import isqrt
from collections import Counter
from itertools import product
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from brute import graceful_perms, encode


def xi(x):
    e = 1
    while (e + 1) * e // 2 <= x - 1:
        e += 1
    return e


def is_bipartite(p):
    n = len(p)
    odd = p[0::2]
    even = p[1::2]
    return max(odd) < min(even) or max(even) < min(odd)


def ext_count(a_prefix, k, R, C):
    """number of a in [k] that extend the prefix (length k-1), with capped rows R and columns C"""
    ca = Counter(a_prefix)
    cb = Counter(i + 2 - a for i, a in enumerate(a_prefix))  # b_i = (i+1)+1-a_i, i 0-based
    cnt = 0
    for a in range(1, k + 1):
        b = k + 1 - a
        if ca[a] >= (1 if a in R else 2):
            continue
        if cb[b] >= (1 if b in C else 2):
            continue
        cnt += 1
    return cnt


def part123(nmax):
    allok = True
    print(" n   G(n)  B(n)  bip.bound  min|max of pi1+pin  max|pi1-pin|  #(|pi1-pin|=n/2)  ")
    for n in range(2, nmax + 1):
        G = B = 0
        smin, smax, dmax = 10 ** 9, 0, 0
        eqdiff = 0
        eq_implies_bip = True
        for p in graceful_perms(n):
            G += 1
            v, w = min(p[0], p[-1]), max(p[0], p[-1])
            smin = min(smin, v + w)
            smax = max(smax, v + w)
            dmax = max(dmax, w - v)
            bip = is_bipartite(p)
            if 2 * (w - v) == n:
                eqdiff += 1
                if not bip:
                    eq_implies_bip = False
            if bip:
                B += 1
                if n % 2 == 0:
                    assert 2 * (w - v) == n, p
                else:
                    assert (v + w == (n + 3) // 2) or (v + w == (3 * n + 1) // 2), p
            if p[0] < p[-1]:  # each edge set once
                a = encode(p)
                R = {v, w}
                C = {n + 1 - v, n + 1 - w}
                for j in range(0, n - 1):
                    k = j + 1
                    pre = a[:j]
                    # all capacities
                    e_all = ext_count(pre, k, R, C)
                    assert e_all >= 1
                    e0 = ext_count(pre, k, set(), set())
                    assert (e0 - 1) ** 2 <= j
                    for x in (v, w):
                        ex = ext_count(pre, k, {x}, set())
                        assert ex * (ex - 1) <= 2 * (x - 1)
                        ec = ext_count(pre, k, set(), {n + 1 - x})
                        assert ec * (ec - 1) <= 2 * (n + 1 - x - 1)
                    # row v, column of w
                    e3 = ext_count(pre, k, {v}, {n + 1 - w})
                    assert e3 * e3 <= 2 * (v + n + 1 - w) - 3 - j, (p, j, e3)
                    e4 = ext_count(pre, k, {v, w}, set())
                    assert e4 * e4 <= 2 * (v + w) - 4 - j, (p, j, e4)
                    e5 = ext_count(pre, k, set(), {n + 1 - v, n + 1 - w})
                    assert e5 * e5 <= 2 * (2 * n + 2 - v - w) - 4 - j
                    if bip:
                        assert e_all * e_all <= n - 1 - j, (p, j, e_all)
        ok = (2 * dmax <= n) and (2 * smin >= n + 3) and (2 * smax <= 3 * n + 1)
        allok &= ok
        bb = n + 1
        for j in range(n - 1):
            bb *= min(1 + isqrt(j), isqrt(n - 1 - j))
        allok &= (B <= bb)
        print(f"{n:2d} {G:6d} {B:5d} {bb:10d}   {smin}|{smax}  (need >= {(n+3)/2}, <= {(3*n+1)/2})   "
              f"{dmax} (<= {n/2})   {eqdiff}  eq=>bipartite: {eq_implies_bip}  ok={ok}")
    return allok


def additive_perms(t):
    """all permutations th of [1..P], P=2t+1, with {r+th(r)} = [t+2, 3t+2] (central window)"""
    P = 2 * t + 1
    lo, hi = t + 2, 3 * t + 2
    res = []
    th = [0] * (P + 1)
    usedc = [False] * (P + 2)
    useds = [False] * (2 * P + 2)

    def rec(r):
        if r > P:
            res.append(tuple(th[1:]))
            return
        for c in range(max(1, lo - r), min(P, hi - r) + 1):
            if usedc[c] or useds[r + c]:
                continue
            usedc[c] = True
            useds[r + c] = True
            th[r] = c
            rec(r + 1)
            usedc[c] = False
            useds[r + c] = False

    rec(1)
    return res


def tri(m):
    return m * (m + 1) // 2 if m > 0 else 0


def block_sequence(thetas):
    """thetas[i-1] = central-window permutation of [1..2i-1]; returns (a_1..a_{g^2})"""
    g = len(thetas)
    a = [0] * (g * g + 1)
    for i in range(1, g + 1):
        th = thetas[i - 1]
        base = tri(i - 2)
        for r in range(1, 2 * i):
            c = th[r - 1]
            k = 2 * base + r + c - 1
            assert (i - 1) ** 2 < k <= i * i
            assert a[k] == 0
            a[k] = base + r
    return a[1:]


def admissible(a):
    ca, cb = Counter(), Counter()
    for k, x in enumerate(a, start=1):
        y = k + 1 - x
        if not (1 <= x <= k):
            return False
        ca[x] += 1
        cb[y] += 1
        if ca[x] > 2 or cb[y] > 2:
            return False
    return True


def part45():
    ok = True
    Z = []
    A002047 = [1, 2, 6, 28, 244, 2544, 35600]
    perms = []
    for t in range(0, 6):
        ps = additive_perms(t)
        perms.append(ps)
        Z.append(len(ps))
    print("additive permutations Z_t, t=0..5:", Z, " matches A002047:", Z == A002047[:6])
    ok &= (Z == A002047[:6])
    # triangular construction: all combinations for g = 4 (1*2*6*28 = 336 sequences of length 16)
    seqs = set()
    for combo in product(*perms[:4]):
        a = block_sequence(combo)
        assert admissible(a), a
        seqs.add(tuple(a))
    print("g=4: number of distinct admissible sequences of length 16 from blocks:", len(seqs),
          "= Z0*Z1*Z2*Z3 =", Z[0] * Z[1] * Z[2] * Z[3])
    ok &= (len(seqs) == Z[0] * Z[1] * Z[2] * Z[3])
    # canonical sequence: theta*(r) = r+g (mod 2g+1) in block g+1
    gmax = 40
    thetas = []
    for i in range(1, gmax + 1):
        g = i - 1
        P = 2 * i - 1
        th = [((r + g - 1) % P) + 1 for r in range(1, P + 1)]
        sums = sorted(r + th[r - 1] for r in range(1, P + 1))
        assert sums == list(range(i + 1, 3 * i)), (i, sums)
        thetas.append(tuple(th))
    a = block_sequence(thetas)
    assert admissible(a)
    ca, cb = Counter(), Counter()
    sharp = True
    for j in range(0, len(a)):
        k = j + 1
        e = sum(1 for x in range(1, k + 1) if ca[x] <= 1 and cb[k + 1 - x] <= 1)
        if e != 1 + isqrt(j):
            sharp = False
            print("canonical sequence: j =", j, "extensions", e, "expected", 1 + isqrt(j))
        ca[a[j]] += 1
        cb[k + 1 - a[j]] += 1
    print(f"canonical sequence of length {len(a)}: exactly 1+isqrt(j) extensions for all j: {sharp}")
    ok &= sharp
    print("first 25 terms of the canonical sequence:", a[:25])
    # compare prod Z_t with N(g^2)
    N = {0: 1}
    for line in open(os.path.join(HERE, "N_60.txt")):
        k, v, c, s = line.split()
        N[int(k)] = int(v)
    prod = 1
    Zfull = [1, 2, 6, 28, 244, 2544, 35600, 659632, 15106128, 425802176, 14409526080, 577386122880]
    for g in range(1, 8):
        prod *= Zfull[g - 1]
        up = 1
        for i in range(1, g + 1):
            up *= i ** (2 * i - 1)
        print(f" g={g}: prod Z_t = {prod}  <=  N({g*g}) = {N[g*g]}  <=  prod i^(2i-1) = {up}  : {prod <= N[g*g] <= up}")
        ok &= (prod <= N[g * g] <= up)
    return ok


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    ok1 = part123(nmax)
    ok2 = part45()
    print("ALL CHECKS PASSED" if (ok1 and ok2) else "SOME CHECK FAILED")
