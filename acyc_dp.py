#!/usr/bin/env python3
"""Exact version (Python integers) of acyc_dp.cpp.

Acyc_x(m) = number of sequences s in A_m({x}, {}) for which the graph H(s) (rows r_a, columns c_b,
edges r_{a_k} c_{b_k}) contains no cycle; x = 0 means no restriction.  By the lemma of Section 6.3,
G(n;x) <= Acyc_x(n-1) and G(n) <= 2 Acyc_0(n-1).

usage: python3 acyc_dp.py M x [x ...]
"""
import sys
def run(x, M, verbose=False):
    cur = {((), (), ()): 1}
    Ns = [1]; nst = [1]
    for j in range(0, M):
        nxt = {}
        for (mu, nu, pairs), cnt in cur.items():
            partner = {}
            for (u, v) in pairs:
                partner[u] = v; partner[v] = u
            for a in range(1, j+2):
                b = j+2-a
                ma = mu[a-1] if a <= j else 0
                nb = nu[b-1] if b <= j else 0
                if ma > (0 if a == x else 1) or nb > 1: continue
                A, B = a, -b
                P = dict(partner)
                if ma == 1 and nb == 1:
                    if P[A] == B: continue          # would close a cycle
                    pa, pb = P[A], P[B]
                    del P[A]; del P[B]
                    P[pa] = pb; P[pb] = pa
                elif ma == 1:
                    pa = P[A]; del P[A]
                    P[pa] = B; P[B] = pa
                elif nb == 1:
                    pb = P[B]; del P[B]
                    P[pb] = A; P[A] = pb
                else:
                    P[A] = B; P[B] = A
                m2 = list(mu) + [0]*(j+1-len(mu)); n2 = list(nu) + [0]*(j+1-len(nu))
                m2[a-1] += 1; n2[b-1] += 1
                key = (tuple(m2), tuple(n2), tuple(sorted((u, v) for u, v in P.items() if u < v)))
                nxt[key] = nxt.get(key, 0) + cnt
        cur = nxt
        Ns.append(sum(cur.values())); nst.append(len(cur))
        if verbose: print(j+1, Ns[-1], len(cur), flush=True)
    return Ns, nst
if __name__ == "__main__":
    M = int(sys.argv[1]); xs = [int(v) for v in sys.argv[2:]] or [0]
    for x in xs:
        Ns, nst = run(x, M)
        print(f"x={x}: number of states at m={M}: {nst[-1]}")
        print("   Acyc_x(m), m=0..%d:" % M, Ns)
        if M >= 2:
            print(f"   quotients at m={M-1}, {M}: {Ns[M-1]/Ns[M-2]:.6f} {Ns[M]/Ns[M-1]:.6f}")
