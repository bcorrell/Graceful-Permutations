#!/usr/bin/env python3
"""Brute-force enumeration of graceful permutations of [n] for small n.

Checks, for every graceful permutation found:
  * the edge encoding a_k (lower endpoint of the edge of length n-k), b_k = k+1-a_k;
  * that (a_k) is "admissible": no value occurs more than twice among the a's
    or among the b's;
  * the excess identity exc(A_j)+exc(B_j) = floor(j/2) for every prefix.
Also tabulates G(n) and G(n;x) (number starting with x).
"""
import sys
from collections import Counter
import os
HERE = os.path.dirname(os.path.abspath(__file__))


def graceful_perms(n):
    """Yield all graceful permutations of {1..n} by DFS."""
    used_v = [False] * (n + 2)
    used_d = [False] * (n + 1)
    perm = []

    def rec():
        if len(perm) == n:
            yield tuple(perm)
            return
        last = perm[-1]
        for v in range(1, n + 1):
            if used_v[v]:
                continue
            d = abs(v - last)
            if used_d[d]:
                continue
            used_v[v] = True
            used_d[d] = True
            perm.append(v)
            yield from rec()
            perm.pop()
            used_v[v] = False
            used_d[d] = False

    for s in range(1, n + 1):
        used_v[s] = True
        perm.append(s)
        yield from rec()
        perm.pop()
        used_v[s] = False


def encode(p):
    n = len(p)
    a = [0] * n  # a[k], k = 1..n-1
    for i in range(n - 1):
        lo, hi = min(p[i], p[i + 1]), max(p[i], p[i + 1])
        d = hi - lo
        k = n - d
        assert a[k] == 0
        a[k] = lo
    return a[1:]


def m(j):
    return (j + 1) ** 2 // 4


def check_admissible(a):
    j = len(a)
    ca, cb = Counter(), Counter()
    sa = sb = 0
    for k in range(1, j + 1):
        x = a[k - 1]
        y = k + 1 - x
        assert 1 <= x <= k and 1 <= y <= k
        ca[x] += 1
        cb[y] += 1
        assert ca[x] <= 2 and cb[y] <= 2
        sa += x
        sb += y
        ea = sa - m(k)
        eb = sb - m(k)
        assert ea >= 0 and eb >= 0 and ea + eb == k // 2, (a, k, ea, eb)


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    oeis = {}
    with open(os.path.join(HERE, "b006967.txt")) as f:
        for line in f:
            i, v = line.split()
            oeis[int(i)] = int(v)
    for n in range(1, nmax + 1):
        cnt = 0
        start = Counter()
        seqs = set()
        for p in graceful_perms(n):
            cnt += 1
            start[p[0]] += 1
            if n >= 2:
                a = encode(p)
                check_admissible(a)
                seqs.add(tuple(a))
        ok = (cnt == oeis[n])
        two_to_one = (n < 2) or (2 * len(seqs) == cnt)
        print(f"n={n:2d} G(n)={cnt:8d} OEIS={oeis[n]:8d} match={ok} 2-to-1={two_to_one} "
              f"G(n;x)={[start[x] for x in range(1, n + 1)]}")


if __name__ == "__main__":
    main()
