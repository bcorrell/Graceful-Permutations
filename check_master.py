#!/usr/bin/env python3
"""Exhaustive check of the master inequality (Proposition 3 of the paper).

For every admissible sequence s of length j <= JMAX (enumerated through the
reachable pairs of multiplicity profiles), for all sets R, C of rows / columns
in [1, j+2] with |R| + |C| <= 2 that s respects (i.e. that s uses at most
once) and for all integers T, T' in [0, j+3]:

   2 e p + 2 rhoR + 2 rhoC + 2 sigma  <=  p^2 + 2 p + j + D^2 ,

where e = |U(s;R,C)|, p = T+T'-j, D = T-T', rhoR = sum_{r in R}(T+1-r),
rhoC = sum_{c in C}(T'+1-c) and sigma = #{u in U : u < j+1-T' or u > T+1}.
Also checks the counting identity  sum_v (j-M(v)) + (j-M'(v)) = j(j+3)/2.
"""
import sys
from itertools import combinations


def states_of_length(jmax):
    """yield (j, mu, nu) for all reachable profile pairs; mu, nu are dicts value->mult"""
    cur = {((), ())}
    yield 0, {}, {}
    for k in range(1, jmax + 1):
        new = set()
        for A, B in cur:
            dA, dB = dict(A), dict(B)
            for a in range(1, k + 1):
                b = k + 1 - a
                if dA.get(a, 0) >= 2 or dB.get(b, 0) >= 2:
                    continue
                nA = dict(dA)
                nA[a] = nA.get(a, 0) + 1
                nB = dict(dB)
                nB[b] = nB.get(b, 0) + 1
                new.add((tuple(sorted(nA.items())), tuple(sorted(nB.items()))))
        cur = new
        for A, B in cur:
            yield k, dict(A), dict(B)


def check(jmax):
    nstates = 0
    ninst = 0
    for j, mu, nu in states_of_length(jmax):
        nstates += 1
        # counting identity
        tot = 0
        for v in range(0, j + 1):
            Mv = sum(m for a, m in mu.items() if a <= v)
            Mpv = sum(m for b, m in nu.items() if b <= v)
            tot += (j - Mv) + (j - Mpv)
        assert 2 * tot == j * (j + 3), (j, mu, nu)
        rows_ok = [r for r in range(1, j + 3) if mu.get(r, 0) <= 1]
        cols_ok = [c for c in range(1, j + 3) if nu.get(c, 0) <= 1]
        choices = [((), ())]
        choices += [((r,), ()) for r in rows_ok]
        choices += [((), (c,)) for c in cols_ok]
        choices += [((r,), (c,)) for r in rows_ok for c in cols_ok]
        choices += [(rr, ()) for rr in combinations(rows_ok, 2)]
        choices += [((), cc) for cc in combinations(cols_ok, 2)]
        for R, C in choices:
            U = [a for a in range(1, j + 2)
                 if mu.get(a, 0) + (a in R) <= 1 and nu.get(j + 2 - a, 0) + ((j + 2 - a) in C) <= 1]
            e = len(U)
            for T in range(0, j + 4):
                for Tp in range(0, j + 4):
                    p = T + Tp - j
                    D = T - Tp
                    sigma = sum(1 for u in U if u < j + 1 - Tp or u > T + 1)
                    rhoR = sum(T + 1 - r for r in R)
                    rhoC = sum(Tp + 1 - c for c in C)
                    lhs = 2 * e * p + 2 * rhoR + 2 * rhoC + 2 * sigma
                    rhs = p * p + 2 * p + j + D * D
                    ninst += 1
                    if lhs > rhs:
                        print("VIOLATION", j, mu, nu, R, C, T, Tp, lhs, rhs)
                        return False
            # the consequences
            if not R and not C:
                assert (e - 1) ** 2 <= j
            if len(R) == 1 and not C:
                assert e * (e - 1) <= 2 * (R[0] - 1)
            if len(C) == 1 and not R:
                assert e * (e - 1) <= 2 * (C[0] - 1)
            if len(R) == 1 and len(C) == 1:
                assert e * e <= 2 * (R[0] + C[0]) - 3 - j
            if len(R) == 2:
                assert e * e <= 2 * (R[0] + R[1]) - 4 - j
            if len(C) == 2:
                assert e * e <= 2 * (C[0] + C[1]) - 4 - j
    print(f"checked {nstates} profile pairs (j <= {jmax}), {ninst} instances of the inequality: all hold")
    return True


if __name__ == "__main__":
    jmax = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    ok = check(jmax)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
