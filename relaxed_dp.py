#!/usr/bin/env python3
"""Exact count N(j) of admissible sequences (a_1..a_j):
   1 <= a_k <= k, no value used more than twice among the a_k,
   no value used more than twice among the b_k = k+1-a_k.

Dynamic programming over states (row profile, column profile).
A profile is stored as (u, tail): values 1..u have multiplicity 2 and
tail lists the multiplicities of u+1, u+2, ... up to the last non-zero one
(tail[0] != 2 unless tail is empty).

For every j it also records the maximum number of one-step extensions over
all admissible sequences of length j (this is c*(j+1) in the paper) and checks
the closed formula   #ext = 1 + (p1+q1)/2 + |P cap Q|.

Optional argument xcap: a row whose capacity is 1 instead of 2 (used for the
count of sequences in which vertex x is an end-vertex of the path).
"""
import sys
from collections import defaultdict


def norm(u, tail):
    tail = list(tail)
    i = 0
    while i < len(tail) and tail[i] == 2:
        i += 1
    u += i
    tail = tail[i:]
    while tail and tail[-1] == 0:
        tail.pop()
    return (u, tuple(tail))


def mult(prof, v):
    u, tail = prof
    if v <= u:
        return 2
    i = v - u - 1
    if i < len(tail):
        return tail[i]
    return 0


def add(prof, v):
    u, tail = prof
    i = v - u - 1
    assert i >= 0
    tail = list(tail)
    if i >= len(tail):
        tail.extend([0] * (i - len(tail) + 1))
    tail[i] += 1
    assert tail[i] <= 2
    return norm(u, tail)


def stats(prof):
    """(number of values with multiplicity 1, set of values with multiplicity 2 beyond u, u)"""
    u, tail = prof
    p1 = sum(1 for t in tail if t == 1)
    return p1


def run(jmax, xcap=None, verbose=True):
    empty = (0, ())
    states = {(empty, empty): 1}
    results = []
    N = 1
    for k in range(1, jmax + 1):
        j = k - 1
        new = defaultdict(int)
        maxext = 0
        for (A, B), w in states.items():
            uA, tA = A
            uB, tB = B
            ext = 0
            # candidate a: non-full rows among 1..k
            for a in range(uA + 1, k + 1):
                ma = mult(A, a)
                cap = 1 if (xcap is not None and a == xcap) else 2
                if ma >= cap:
                    continue
                b = k + 1 - a
                if b <= uB:
                    continue
                if mult(B, b) >= 2:
                    continue
                ext += 1
                new[(add(A, a), add(B, b))] += w
            if xcap is None:
                # check the closed formula for the number of extensions
                p1 = stats(A)
                q1 = stats(B)
                pq = 0
                for a in range(1, k + 1):
                    if mult(A, a) == 2 and mult(B, k + 1 - a) == 2:
                        pq += 1
                assert 2 * ext == 2 + p1 + q1 + 2 * pq, (A, B, ext, p1, q1, pq)
            if ext > maxext:
                maxext = ext
        Nk = sum(new.values())
        results.append((k, Nk, maxext, len(new)))
        if verbose:
            print(f"k={k:3d}  N(k)={Nk}  c*(k)={maxext}  states={len(new)}  ratio={Nk / N:.4f}", flush=True)
        N = Nk
        states = new
    return results


if __name__ == "__main__":
    jmax = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    xcap = int(sys.argv[2]) if len(sys.argv) > 2 else None
    run(jmax, xcap)
