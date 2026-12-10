#!/usr/bin/env python3
"""
transfer.py -- the transfer matrix for a prescribed first entry x
(section "A prescribed first entry: the transfer matrix" of the paper).

For a fixed x >= 1 the program runs, for j = 0, 1, ..., JMAX, through all
classes of sequences s in A°_j({x}, {}): admissible sequences of length j in
which x occurs at most once among the a_k and for which the graph H(s) has no
cycle.  Two sequences are in the same class if they have the same pair
(mu_s, nu_s) and the same pairing of the ends of the path components of H(s).
With the option --plain cycles are allowed and a class is a pair (mu_s, nu_s).

For every class with j >= 4x-3 it checks

 1. the defect identity and its corollary: mu_s(x) = 1, and the defect that
    is not caused by the row x equals x-1;
 2. that mu_s and nu_s agree with the staircase outside the window
    T+i, T'+i (2-x <= i <= x), where T = ceil(j/2), T' = floor(j/2), and
    that U(s;{x},{}) consists of the numbers T+i in the window with
    mu_s(T+i) <= 1 and nu_s(T'+2-i) <= 1;
 3. that the class is determined by j and its local configuration, and that
    the table of transitions between local configurations is the same for j
    and j+2;
 4. (without --plain) that the property "s = s(pi) for a graceful permutation
    pi of [j+1] with first entry x" depends only on the local configuration
    and the parity of j, and that the number of such sequences equals G(j+1;x)
    (file Gnx_moriyama.txt, n >= 5); the same for bipartite permutations
    (file Bnx.txt, if it contains the value).

It prints N°_x(j) (or N_x(j)), G(j+1;x), the number of bipartite graceful
permutations of [j+1] with first entry x, the number of local configurations,
and estimates of the growth rates.

usage:  python3 transfer.py X JMAX [--plain]
        python3 transfer.py 0 JMAX       (defect identity for all admissible
                                          sequences of length <= JMAX)
"""
import sys
from collections import defaultdict


def defect(mu, nu, j):
    """Total defect of (mu, nu) relative to T = ceil(j/2), T' = floor(j/2)."""
    T, Tp = (j + 1) // 2, j // 2
    g = lambda arr, v: arr[v - 1] if v <= len(arr) else 0
    d = sum((T + 1 - a) * (2 - g(mu, a)) for a in range(1, T + 1))
    d += sum((a - T - 1) * g(mu, a) for a in range(T + 2, len(mu) + 1))
    d += sum((Tp + 1 - b) * (2 - g(nu, b)) for b in range(1, Tp + 1))
    d += sum((b - Tp - 1) * g(nu, b) for b in range(Tp + 2, len(nu) + 1))
    return d


def extensions(state, j, x, acyclic):
    """All (a, new state) for the extensions of a class of length j."""
    mu, nu, pairs = state
    partner = {}
    for (u, v) in pairs:
        partner[u] = v
        partner[v] = u
    out = []
    for a in range(1, j + 2):
        b = j + 2 - a
        ma = mu[a - 1] if a <= len(mu) else 0
        nb = nu[b - 1] if b <= len(nu) else 0
        if ma > (0 if a == x else 1) or nb > 1:
            continue
        P = partner
        if acyclic:
            P = dict(partner)
            A, B = a, -b                     # row vertex r_a, column vertex c_b
            if ma == 1 and nb == 1:
                if P[A] == B:
                    continue                 # the new edge would close a cycle
                pa, pb = P[A], P[B]
                del P[A], P[B]
                P[pa] = pb
                P[pb] = pa
            elif ma == 1:
                pa = P[A]
                del P[A]
                P[pa] = B
                P[B] = pa
            elif nb == 1:
                pb = P[B]
                del P[B]
                P[pb] = A
                P[A] = pb
            else:
                P[A] = B
                P[B] = A
        m2 = list(mu) + [0] * (a - len(mu))
        n2 = list(nu) + [0] * (b - len(nu))
        m2[a - 1] += 1
        n2[b - 1] += 1
        new_pairs = tuple(sorted((u, v) for u, v in P.items() if u < v)) if acyclic else ()
        out.append((a, (tuple(m2), tuple(n2), new_pairs)))
    return out


def local_configuration(state, j, x):
    """(key, ok): the local configuration of a class and whether the class
    agrees with the staircase outside the window."""
    mu, nu, pairs = state
    T, Tp = (j + 1) // 2, j // 2
    g = lambda arr, v: arr[v - 1] if 1 <= v <= len(arr) else (2 if v < 1 else 0)
    lo, hi = 2 - x, x
    ok = True
    for a in range(1, max(len(mu), T) + 2):
        if a == x or T + lo <= a <= T + hi:
            continue
        ok &= g(mu, a) == (2 if a < T + lo else 0)
    for b in range(1, max(len(nu), Tp) + 2):
        if Tp + lo <= b <= Tp + hi:
            continue
        ok &= g(nu, b) == (2 if b < Tp + lo else 0)

    def name(v):
        if v > 0:
            return ("X", 0) if v == x else ("r", v - T)
        return ("c", -v - Tp)

    for (u, v) in pairs:
        for w in (u, v):
            nm = name(w)
            ok &= nm[0] == "X" or lo <= nm[1] <= hi
    key = (tuple(g(mu, T + i) for i in range(lo, hi + 1)),
           tuple(g(nu, Tp + i) for i in range(lo, hi + 1)),
           tuple(sorted(tuple(sorted((name(u), name(v)))) for (u, v) in pairs)))
    return key, ok


def closed(state, j, x):
    """(is s = s(pi) for a graceful permutation pi of [j+1] with pi_1 = x ?,
        is pi bipartite ?)"""
    mu, nu, pairs = state
    n = j + 1
    g = lambda arr, v: arr[v - 1] if 1 <= v <= len(arr) else 0
    if g(mu, x) + g(nu, n + 1 - x) != 1:
        return False, False
    glued = []
    for v in range(1, n + 1):
        d = g(mu, v) + g(nu, n + 1 - v)
        if d < 1 or d > 2:
            return False, False
        if g(mu, v) >= 1 and g(nu, n + 1 - v) >= 1:
            glued.append(v)                  # r_v and c_{n+1-v} are both ends
    comp = {}
    for idx, (u, v) in enumerate(pairs):
        comp[u] = idx
        comp[v] = idx
    parent = list(range(len(pairs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for v in glued:
        i, k = find(comp[v]), find(comp[-(n + 1 - v)])
        if i == k:
            return False, False              # identifying the two ends of a path
        parent[i] = k
    lower = [a for a in range(1, n + 1) if g(mu, a) > 0]
    upper = [n + 1 - b for b in range(1, n + 1) if g(nu, b) > 0]
    return True, max(lower) < min(upper)


def read_table(fname):
    """rows 'n v1 v2 ...' -> {n: [v1, v2, ...]}"""
    d = {}
    try:
        for line in open(fname):
            p = line.split()
            if p and p[0].isdigit():
                d[int(p[0])] = [int(t) for t in p[1:]]
    except OSError:
        pass
    return d


def main():
    x, J = int(sys.argv[1]), int(sys.argv[2])
    plain = "--plain" in sys.argv
    acyclic = not plain
    if x == 0:
        cur = {((), (), ()): 1}
        ok = True
        for j in range(0, J + 1):
            ok &= all(defect(mu, nu, j) == (j + 1) // 2 for (mu, nu, _) in cur)
            print("j=%2d  N(j)=%d  classes=%d" % (j, sum(cur.values()), len(cur)))
            if j < J:
                nxt = defaultdict(int)
                for st, c in cur.items():
                    for a, st2 in extensions(st, j, 0, False):
                        nxt[st2] += c
                cur = nxt
        print("defect identity (total defect = ceil(j/2)) for all classes:", ok)
        print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
        return

    Gdata = read_table("Gnx_moriyama.txt")
    Bdata = {}
    try:
        for line in open("Bnx.txt"):
            p = line.split()
            if len(p) == 4 and p[0].isdigit():
                Bdata[(int(p[0]), int(p[1]))] = int(p[3])
    except OSError:
        pass

    j0 = 4 * x - 3
    cur = {((), (), ()): 1}
    N, Gauto, Bauto, nconf = {}, {}, {}, {}
    tables = {}
    closed_of = {}
    ok_defect = ok_window = ok_key = ok_closed = ok_G = ok_B = ok_U = True
    nG = nB = 0
    for j in range(0, J + 1):
        N[j] = sum(cur.values())
        T = (j + 1) // 2
        keys = {}
        g_count = b_count = 0
        table = {}
        nxt = defaultdict(int)
        for st, c in cur.items():
            mu, nu, pairs = st
            exts = extensions(st, j, x, acyclic)
            if j < J:
                for a, st2 in exts:
                    nxt[st2] += c
            if acyclic:
                cl, bp = closed(st, j, x)
                g_count += c * cl
                b_count += c * bp
            if j >= j0:
                mx = mu[x - 1] if x <= len(mu) else 0
                ok_defect &= mx == 1 and defect(mu, nu, j) - (T + 1 - x) == x - 1
                key, okw = local_configuration(st, j, x)
                ok_window &= okw
                val = lambda arr, v: arr[v - 1] if 1 <= v <= len(arr) else 0
                formula = [T + i for i in range(2 - x, x + 1)
                           if val(mu, T + i) <= 1 and val(nu, j // 2 + 2 - i) <= 1]
                all_ext = exts if plain else extensions(st, j, x, False)
                ok_U &= formula == sorted(a for a, _ in all_ext)
                ok_key &= key not in keys          # the class is determined by j and the key
                keys[key] = st
                if j + 1 >= j0 and j < J:
                    table[key] = sorted((a - T, local_configuration(st2, j + 1, x)[0]) for a, st2 in exts)
                if acyclic:
                    old = closed_of.setdefault((j % 2, key), (cl, bp))
                    ok_closed &= old == (cl, bp)
        if j >= j0:
            nconf[j] = len(keys)
            if j < J:
                tables[j] = table
        if acyclic:
            Gauto[j + 1], Bauto[j + 1] = g_count, b_count
            n = j + 1
            if n in Gdata and x <= len(Gdata[n]):
                ok_G &= Gdata[n][x - 1] == g_count
                nG += 1
            if (n, x) in Bdata:
                ok_B &= Bdata[(n, x)] == b_count
                nB += 1
        cur = nxt
    # the transition from a local configuration depends only on the parity of j ...
    ok_period = all(tables[j][k] == tables[j + 2][k]
                    for j in tables if j + 2 in tables for k in tables[j] if k in tables[j + 2])
    # ... and from some point on the same configurations occur
    stable = [j for j in tables if j + 2 in tables and set(tables[j]) == set(tables[j + 2])]
    first_stable = min((j for j in tables if all(i in stable for i in tables if i >= j and i + 2 in tables)),
                       default=None)

    name = "N_x" if plain else "N°_x"
    print("x = %d, %s" % (x, "cycles allowed" if plain else "no cycles"))
    print("  j  %s(j)%s  local configurations" % (name, "" if plain else "  G(j+1;x)  bipartite(j+1;x)"))
    for j in range(0, J + 1):
        extra = "" if plain else "  %d  %d" % (Gauto[j + 1], Bauto[j + 1])
        print("%3d  %d%s  %s" % (j, N[j], extra, nconf.get(j, "-")))
    print("checks for %d <= j <= %d:" % (j0, J))
    print("  mu(x) = 1 and remaining defect = x-1 ............", ok_defect)
    print("  staircase outside the window ....................", ok_window)
    print("  formula for U(s;{x},{}) .........................", ok_U)
    print("  class determined by j and local configuration ...", ok_key)
    print("  transitions depend only on the parity of j ......", ok_period,
          "(%d comparisons)" % sum(1 for j in tables if j + 2 in tables))
    print("  the same local configurations occur for j and j+2 from j =", first_stable)
    ok = ok_defect and ok_window and ok_key and ok_period and ok_U
    if acyclic:
        print("  'graceful' depends only on local configuration ..", ok_closed)
        print("  closed sequences = G(j+1;x) of Gnx_moriyama.txt ..", ok_G, "(%d values)" % nG)
        print("  bipartite ones = Bnx.txt ........................", ok_B, "(%d values)" % nB)
        ok = ok and ok_closed and ok_G and ok_B
    print("number of local configurations for the two parities:",
          nconf.get(J - 1), nconf.get(J))
    if J >= j0 + 14:
        r = lambda u, k: (u[k] / u[k - 12]) ** (1.0 / 12)
        line = "growth rates ((u(k)/u(k-12))^(1/12) at the end of the range): %s %.6f" % (name, r(N, J))
        if acyclic:
            line += "   G %.6f   bipartite %.6f" % (r(Gauto, J + 1), r(Bauto, J + 1))
        print(line)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
