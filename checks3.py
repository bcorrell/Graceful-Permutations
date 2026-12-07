#!/usr/bin/env python3
"""Checks of three statements of Section 5 of the paper.

(1) The j longest edges of a graceful permutation of [n] form at most
    floor(sqrt(j)) paths (remark after the lemma on the number of extensions);
    checked for all graceful permutations of [n], n <= NMAX.
(2) Part (b) of the corollary to the main inequality is sharp for every x:
    for g = xi(x) and every block sequence s of length g^2,
    U(s) = {Delta_{g-1}+1, ..., Delta_g+1} and |U(s;{x},{})| = g.
    Checked for all block sequences with g <= 4 and for the sequence of the
    sharpness proposition with g <= GMAX.
(3) Every admissible sequence has at least one extension (so N is
    non-decreasing); checked for all admissible sequences of length <= 12.

usage: python3 checks3.py [NMAX [GMAX]]      (defaults 11 30)
"""
import sys
from math import isqrt
from itertools import permutations, product


def graceful_perms(n):
    out = []
    used = [False] * (n + 1)
    dused = [False] * n
    p = []

    def rec():
        if len(p) == n:
            out.append(tuple(p))
            return
        for v in range(1, n + 1):
            if used[v]:
                continue
            if p:
                d = abs(v - p[-1])
                if dused[d]:
                    continue
                dused[d] = True
            used[v] = True
            p.append(v)
            rec()
            p.pop()
            used[v] = False
            if p:
                dused[abs(v - p[-1])] = False

    rec()
    return out


def xi(x):
    g = 1
    while (g + 1) * g // 2 <= x - 1:
        g += 1
    return g


def tri(i):
    return i * (i + 1) // 2 if i >= 0 else 0


def zset(t):
    """all permutations theta of [2t+1] with {r+theta(r)} = {t+2..3t+2}"""
    n = 2 * t + 1
    target = set(range(t + 2, 3 * t + 3))
    res = []
    for th in permutations(range(1, n + 1)):
        if {r + th[r - 1] for r in range(1, n + 1)} == target:
            res.append(th)
    return res


def block_sequence(thetas):
    g = len(thetas)
    a = [0] * (g * g + 1)
    for i in range(1, g + 1):
        th = thetas[i - 1]
        for r in range(1, 2 * i):
            k = (i - 1) * (i - 2) + r + th[r - 1] - 1
            assert a[k] == 0
            a[k] = tri(i - 2) + r
    return a[1:]


def canonical_theta(i):
    return tuple(r + i - 1 if r <= i else r - i for r in range(1, 2 * i))


def U(s, R=(), C=()):
    j = len(s)
    mu = {}
    nu = {}
    for k, a in enumerate(s, start=1):
        mu[a] = mu.get(a, 0) + 1
        b = k + 1 - a
        nu[b] = nu.get(b, 0) + 1
    assert all(v <= 2 for v in mu.values()) and all(v <= 2 for v in nu.values())
    return [a for a in range(1, j + 2)
            if mu.get(a, 0) + (a in R) <= 1 and nu.get(j + 2 - a, 0) + ((j + 2 - a) in C) <= 1], mu, nu


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    gmax = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    ok = True
    # (1)
    for n in range(2, nmax + 1):
        good = True
        for p in graceful_perms(n):
            edges = sorted(((abs(p[i] - p[i + 1]), p[i], p[i + 1]) for i in range(n - 1)), reverse=True)
            # The edges of a graceful permutation form a path, so a new edge
            # with 0, 1 or 2 end vertices already used starts a new component,
            # extends one, or joins two, respectively.
            touched = set()
            comps = 0
            for j, (_, u, v) in enumerate(edges, start=1):
                comps += 1 - (u in touched) - (v in touched)
                touched.add(u)
                touched.add(v)
                if comps > isqrt(j):
                    good = False
        ok &= good
        print(f"(1) n={n:2d}: number of paths formed by the j longest edges <= floor(sqrt(j)) for all j: {good}")
    # (2)
    zs = {t: zset(t) for t in range(0, 4)}
    print("    numbers Z_0..Z_3 of additive permutations:", [len(zs[t]) for t in range(4)])
    for g in range(1, 5):
        cnt = 0
        good = True
        for thetas in product(*[zs[i - 1] for i in range(1, g + 1)]):
            s = block_sequence(thetas)
            u, mu, nu = U(s)
            if u != list(range(tri(g - 1) + 1, tri(g) + 2)):
                good = False
            for x in range(tri(g - 1) + 1, tri(g) + 1):
                assert xi(x) == g
                if mu.get(x, 0) != 1 or len(U(s, R=(x,))[0]) != g:
                    good = False
            cnt += 1
        ok &= good
        print(f"(2) g={g}: all {cnt} block sequences of length {g*g}: U(s) and |U(s;{{x}},{{}})| = xi(x) as claimed: {good}")
    good = True
    for g in range(1, gmax + 1):
        s = block_sequence([canonical_theta(i) for i in range(1, g + 1)])
        u, mu, nu = U(s)
        if u != list(range(tri(g - 1) + 1, tri(g) + 2)):
            good = False
        for x in range(tri(g - 1) + 1, tri(g) + 1):
            if xi(x) != g or mu.get(x, 0) != 1 or len(U(s, R=(x,))[0]) != g:
                good = False
    ok &= good
    print(f"(2) canonical block sequences, g <= {gmax} (x <= {tri(gmax)}): {good}")
    # (3)
    cur = {((), ())}
    good = True
    for k in range(1, 13):
        new = set()
        for A, B in cur:
            dA, dB = dict(A), dict(B)
            ext = 0
            for a in range(1, k + 1):
                b = k + 1 - a
                if dA.get(a, 0) >= 2 or dB.get(b, 0) >= 2:
                    continue
                ext += 1
                nA = dict(dA); nA[a] = nA.get(a, 0) + 1
                nB = dict(dB); nB[b] = nB.get(b, 0) + 1
                new.add((tuple(sorted(nA.items())), tuple(sorted(nB.items()))))
            if ext < 1:
                good = False
        cur = new
    ok &= good
    print(f"(3) every admissible sequence of length <= 11 has an extension: {good}")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
