#!/usr/bin/env python3
"""Brute-force checks for the acyclic refinement (Sections 6.1 and 7.2 of the paper).

For a sequence s = (a_1,...,a_m) with b_k = k+1-a_k let H(s) be the bipartite
graph whose vertices are the "rows" 1,2,... and the "columns" 1,2,... and whose
edges join row a_k to column b_k (k = 1..m).

(1) For every graceful permutation pi of [n], n <= NMAX, the graph H(s(pi)) has
    no cycle (Lemma "acyclic").
(2) The number of admissible sequences s of length m in which x occurs at most
    once among the a_k and for which H(s) has no cycle, counted by plain
    enumeration with a union-find structure, is printed for m <= MMAX and
    x = 0 (no restriction), 1, ..., XMAX.  The output can be compared with the
    dynamic programme dp_acyc.cpp (which only keeps the multiplicities and
    the pairing of the path ends).
(3) G(n;x) <= (number counted in (2) with m = n-1), for n <= NMAX.

usage: python3 acyclic_check.py [NMAX [MMAX [XMAX]]]     (defaults 11 13 6)
"""
import sys


def graceful_perms(n):
    """all graceful permutations of [n] by depth-first search"""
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
            if len(p) >= 1:
                dused[abs(v - p[-1])] = False

    rec()
    return out


def encode(p):
    n = len(p)
    a = [0] * n
    for i in range(n - 1):
        u, v = sorted((p[i], p[i + 1]))
        a[n - (v - u)] = u
    return a[1:]


class DSU:
    def __init__(self):
        self.par = {}

    def find(self, v):
        par = self.par
        if v not in par:
            par[v] = v
            return v
        root = v
        while par[root] != root:
            root = par[root]
        while par[v] != root:
            par[v], v = root, par[v]
        return root

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.par[ru] = rv
        return True


def is_acyclic(s):
    d = DSU()
    for k, a in enumerate(s, start=1):
        b = k + 1 - a
        if not d.union(("r", a), ("c", b)):
            return False
    return True


def count_acyclic(mmax, x):
    """counts[m] = number of acyclic sequences in A_m({x}, {})  (x = 0: no cap)"""
    counts = [0] * (mmax + 1)
    mu = {}
    nu = {}
    par = {}

    def find(v):
        while par.get(v, v) != v:
            v = par[v]
        return v

    def rec(k):
        counts[k - 1] += 1
        if k > mmax:
            return
        for a in range(1, k + 1):
            b = k + 1 - a
            if mu.get(a, 0) >= (1 if a == x else 2) or nu.get(b, 0) >= 2:
                continue
            ra, rb = find(("r", a)), find(("c", b))
            if ra == rb:
                continue
            par[ra] = rb          # no path compression: easy to undo
            mu[a] = mu.get(a, 0) + 1
            nu[b] = nu.get(b, 0) + 1
            rec(k + 1)
            mu[a] -= 1
            nu[b] -= 1
            del par[ra]

    rec(1)
    return counts


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    mmax = int(sys.argv[2]) if len(sys.argv) > 2 else 13
    xmax = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    ok = True
    counts = {x: count_acyclic(mmax, x) for x in range(0, xmax + 1)}
    for x in range(0, xmax + 1):
        print(f"x={x}: acyclic counts for m=0..{mmax}:", counts[x])
    for n in range(2, nmax + 1):
        perms = graceful_perms(n)
        acyc = all(is_acyclic(encode(p)) for p in perms)
        line = f"n={n:2d} G(n)={len(perms):6d} all H(s(pi)) acyclic: {acyc}"
        ok &= acyc
        if n - 1 <= mmax:
            b0 = len(perms) <= 2 * counts[0][n - 1]
            ok &= b0
            line += f"  G(n) <= 2*Acyc(n-1)={2 * counts[0][n - 1]}: {b0}"
            for x in range(1, min(xmax, n) + 1):
                gx = sum(1 for p in perms if p[0] == x)
                bx = gx <= counts[x][n - 1]
                ok &= bx
                if not bx:
                    line += f"  FAIL x={x}"
        print(line)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
