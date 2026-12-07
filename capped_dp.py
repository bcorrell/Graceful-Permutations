#!/usr/bin/env python3
"""DP over admissible sequences with some rows / columns of capacity 1.

Rows in R and columns in C have capacity 1 (they model end-vertices of the
path); every other row/column has capacity 2.  For each length j we record the
maximum number of admissible one-step extensions, to be compared with

  (i)   (e-1)^2 <= j                         (always)
  (ii)  e(e-1)/2 <= x-1                      if x in R  (or x in C)
  (iii) e^2 <= 2(r+c) - 3 - j                if r in R and c in C
  (iv)  e^2 <= 2(r1+r2) - 4 - j              if r1 != r2 both in R (or both in C)
"""
import sys
from collections import defaultdict
from math import isqrt


def mult(prof, v):
    return prof.get(v, 0)


def run(jmax, R=(), C=()):
    R = frozenset(R)
    C = frozenset(C)
    states = {((), ()): 1}
    out = []
    for k in range(1, jmax + 1):
        new = defaultdict(int)
        maxext = 0
        for (A, B), w in states.items():
            dA = dict(A)
            dB = dict(B)
            ext = 0
            for a in range(1, k + 1):
                capa = 1 if a in R else 2
                if dA.get(a, 0) >= capa:
                    continue
                b = k + 1 - a
                capb = 1 if b in C else 2
                if dB.get(b, 0) >= capb:
                    continue
                ext += 1
                nA = dict(dA)
                nA[a] = nA.get(a, 0) + 1
                nB = dict(dB)
                nB[b] = nB.get(b, 0) + 1
                new[(tuple(sorted(nA.items())), tuple(sorted(nB.items())))] += w
            maxext = max(maxext, ext)
        out.append((k - 1, maxext, sum(new.values())))
        states = new
        if not states:
            break
    return out  # list of (j, max extensions of a sequence of length j, N_{R,C}(j+1))


def xi(x):
    e = 1
    while (e + 1) * e // 2 <= x - 1:
        e += 1
    return e


if __name__ == "__main__":
    ok = True
    # (i) and (ii): one capped row
    J = 22
    print("one capped row x: max extensions for j=0..%d" % (J - 1))
    for x in range(1, 12):
        res = run(J, R=(x,))
        mx = [m for _, m, _ in res]
        bound = [min(1 + isqrt(j), xi(x)) for j in range(len(mx))]
        good = all(m <= b for m, b in zip(mx, bound))
        ok &= good
        attained = max(mx)
        print(f" x={x:2d} xi={xi(x)} max over j = {attained}  all within bound: {good}  "
              f"N_x(j) for j=1..: {[n for _, _, n in res][:12]}")
    # one capped column
    for c in range(1, 8):
        res = run(J, C=(c,))
        mx = [m for _, m, _ in res]
        bound = [min(1 + isqrt(j), xi(c)) for j in range(len(mx))]
        ok &= all(m <= b for m, b in zip(mx, bound))
    # (iii) one capped row and one capped column
    print("capped row r and capped column c: check e^2 <= 2(r+c)-3-j, and length of longest sequence")
    for r in range(1, 8):
        for c in range(1, 8):
            res = run(30, R=(r,), C=(c,))
            for j, m, n in res:
                if m > 0:
                    if not (m * m <= 2 * (r + c) - 3 - j and (m - 1) ** 2 <= j):
                        ok = False
                        print("VIOLATION", r, c, j, m)
            # the last j with m>0 must satisfy 1 <= 2(r+c)-3-j, i.e. j <= 2(r+c)-4
            jlast = max([j for j, m, n in res if m > 0], default=-1)
            if jlast > 2 * (r + c) - 4:
                ok = False
                print("VIOLATION length", r, c, jlast)
            if r <= 3 and c <= 3:
                print(f"  r={r} c={c}: longest extendable j = {jlast}  (bound 2(r+c)-4 = {2*(r+c)-4})")
    # (iv) two capped rows
    print("two capped rows r1<r2: check e^2 <= 2(r1+r2)-4-j")
    for r1 in range(1, 7):
        for r2 in range(r1 + 1, 9):
            res = run(34, R=(r1, r2))
            for j, m, n in res:
                if m > 0 and not (m * m <= 2 * (r1 + r2) - 4 - j):
                    ok = False
                    print("VIOLATION", r1, r2, j, m)
            jlast = max([j for j, m, n in res if m > 0], default=-1)
            if r1 <= 2 and r2 <= 4:
                print(f"  r1={r1} r2={r2}: longest extendable j = {jlast}  (bound 2(r1+r2)-5 = {2*(r1+r2)-5})")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
