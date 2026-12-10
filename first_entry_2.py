#!/usr/bin/env python3
"""
first_entry_2.py -- checks every statement of the subsection "First entry 2"
(lemmas on the three types, on the extensions and on closed sequences, the
proposition and the theorem on first entry 2).

For 5 <= j <= JMAX and every class of sequences s in A°_j({2}, {}) (same pair
(mu_s, nu_s), same pairing of the path ends of H(s)) the program determines

  * the two words mu~ = mu_s + 1_{2} and nu_s, which of them has an even sum,
    and the type I, II or III of the pair (lemma on the three types);
  * the vertices of degree one and, for type III, the pairing III_1, III_2 or
    III_3;
  * all extensions, as pairs (alpha, beta) of positions relative to the
    frontiers of the even and the odd word, and the type of each extension
    (lemma on the extensions);
  * whether s = s(pi) for a graceful permutation pi of [j+1] with first entry
    2, and whether pi is bipartite (lemma on closed sequences),

and compares all of this with the tables of the paper.  It then checks the
counting formulas and the recurrences of the theorem on first entry 2, using
an independent enumeration of the graceful permutations with first entry 2
for n <= NBRUTE and the files Gnx_moriyama.txt and Bnx.txt.

usage:  python3 first_entry_2.py [JMAX [NBRUTE]]      (defaults 70 and 13)
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from transfer import extensions, closed, read_table  # noqa: E402

X = 2
# the tables of the paper
MOVES = {
    "I": {((2, 0), "II")},
    "II": {((1, 1), "III_3")},
    "III_1": {((1, 1), "I"), ((0, 2), "III_2")},
    "III_2": {((0, 2), "III_3")},
    "III_3": {((1, 1), "I"), ((0, 2), "III_1")},
}
PLAIN_MOVES = {"I": {((2, 0), "II")}, "II": {((1, 1), "III")}, "III": {((1, 1), "I"), ((0, 2), "III")}}
CLOSED = {"I", "III_1", "III_3"}
BIPARTITE = {"I"}


def word(arr):
    w = list(arr)
    while w and w[-1] == 0:
        w.pop()
    return w


def classify(state, j, acyclic):
    """type of a class, and the translation of vertices into names e_i, o_i."""
    mu, nu, pairs = state
    T, Tp = (j + 1) // 2, j // 2
    mut = list(mu) + [0] * max(0, X - len(mu))
    assert mut[X - 1] == 1
    mut[X - 1] += 1
    wm, wn = word(mut), word(nu)
    assert sum(wm) == j + 1 and sum(wn) == j
    rows_even = sum(wm) % 2 == 0
    we, F = (wm, T) if rows_even else (wn, Tp)
    wo, Fo = (wn, Tp) if rows_even else (wm, T)
    assert sum(we) == 2 * F and sum(wo) == 2 * Fo + 1 and F + Fo == j
    if we == [2] * F and wo == [2] * (Fo - 1) + [1, 2]:
        typ, ones = "I", {("o", 0)}
    elif we == [2] * F and wo == [2] * Fo + [0, 1]:
        typ, ones = "II", {("o", 2)}
    elif we == [2] * (F - 1) + [1, 1] and wo == [2] * Fo + [1]:
        typ, ones = "III", {("e", 0), ("e", 1), ("o", 1)}
    else:
        raise AssertionError("unexpected pair of words %r %r" % (we, wo))

    def name(v):                       # v > 0: row vertex r_v;  v < 0: column vertex c_{-v}
        if v == X:
            return ("r2", 0)
        is_row = v > 0
        pos = abs(v)
        if is_row == rows_even:
            return ("e", pos - F)
        return ("o", pos - Fo)

    if acyclic:
        named = {frozenset((name(u), name(v))) for (u, v) in pairs}
        ends = {nm for pr in named for nm in pr}
        assert ends == ones | {("r2", 0)}, (ends, ones)
        if typ == "III":
            r2, e0, e1, o1 = ("r2", 0), ("e", 0), ("e", 1), ("o", 1)
            for label, pairing in (("III_1", ((r2, o1), (e0, e1))),
                                   ("III_2", ((r2, e0), (o1, e1))),
                                   ("III_3", ((r2, e1), (o1, e0)))):
                if named == {frozenset(p) for p in pairing}:
                    typ = label
            assert typ != "III"
    return typ, rows_even, F, Fo


def run(J, acyclic):
    cur = {((), (), ()): 1}
    counts, totals, G, Bip = {}, {}, {}, {}
    ok_moves = ok_closed = ok_rename = True
    table = MOVES if acyclic else PLAIN_MOVES
    for j in range(0, J + 1):
        totals[j] = sum(cur.values())
        cnt = defaultdict(int)
        g = b = 0
        nxt = defaultdict(int)
        for st, c in cur.items():
            exts = extensions(st, j, X, acyclic)
            for a, st2 in exts:
                nxt[st2] += c
            if acyclic:
                cl, bp = closed(st, j, X)
                g += c * cl
                b += c * bp
            if j >= 5:
                typ, rows_even, F, Fo = classify(st, j, acyclic)
                cnt[typ] += c
                if acyclic:
                    ok_closed &= (cl == (typ in CLOSED)) and (bp == (typ in BIPARTITE))
                found = set()
                for a, st2 in exts:
                    bcol = j + 2 - a
                    alpha, beta = (a - F, bcol - Fo) if rows_even else (bcol - F, a - Fo)
                    assert alpha + beta == 2
                    typ2, rows_even2, F2, Fo2 = classify(st2, j + 1, acyclic)
                    # the even word becomes the odd word with the same frontier, and conversely
                    ok_rename &= (rows_even2 != rows_even) and Fo2 == F and F2 == Fo + 1
                    found.add(((alpha, beta), typ2))
                ok_moves &= found == table[typ]
        counts[j] = dict(cnt)
        if acyclic:
            G[j + 1], Bip[j + 1] = g, b
        cur = nxt
    return counts, totals, G, Bip, ok_moves, ok_closed, ok_rename


def brute(n, first):
    """graceful permutations of [n] with the given first entry, and the bipartite ones, by plain search"""
    res = [0, 0]

    def go(seq, used, diffs):
        if len(seq) == n:
            lower = max(min(seq[i], seq[i + 1]) for i in range(n - 1)) if n > 1 else 0
            upper = min(max(seq[i], seq[i + 1]) for i in range(n - 1)) if n > 1 else 1
            res[0] += 1
            res[1] += lower < upper
            return
        last = seq[-1]
        for v in range(1, n + 1):
            d = abs(v - last)
            if not used[v] and not diffs[d]:
                used[v] = diffs[d] = True
                seq.append(v)
                go(seq, used, diffs)
                seq.pop()
                used[v] = diffs[d] = False

    if first > n:
        return 0, 0
    used = [False] * (n + 2)
    used[first] = True
    go([first], used, [False] * (n + 1))
    return tuple(res)


def main():
    J = int(sys.argv[1]) if len(sys.argv) > 1 else 70
    NB = int(sys.argv[2]) if len(sys.argv) > 2 else 13
    ok = True

    def report(text, value):
        nonlocal ok
        ok &= bool(value)
        print("%-78s %s" % (text, bool(value)))

    counts, N0, G, Bip, ok_moves, ok_closed, ok_rename = run(J, True)
    report("three types I, II, III for every class, 5 <= j <= %d (no exception raised)" % J, True)
    report("extensions of the decorated types agree with the table", ok_moves)
    report("the even word becomes the odd word (same frontier), the odd word the even one (frontier + 1)", ok_rename)
    report("closed <=> type I, III_1 or III_3;  bipartite <=> type I", ok_closed)

    c = lambda j, t: counts[j].get(t, 0)
    y = {j: c(j, "III_3") for j in range(5, J + 1)}
    report("counts: III_1(j)=y(j-1), III_2(j)=y(j-2), I(j)=y(j-1)+y(j-2), II(j)=y(j-2)+y(j-3)  (j >= 8)",
           all(c(j, "III_1") == y[j - 1] and c(j, "III_2") == y[j - 2] and c(j, "I") == y[j - 1] + y[j - 2]
               and c(j, "II") == y[j - 2] + y[j - 3] for j in range(8, J + 1)))
    report("y(j) = 2y(j-3) + y(j-4)  (j >= 9)", all(y[j] == 2 * y[j - 3] + y[j - 4] for j in range(9, J + 1)))
    report("N°_2(j) = y(j)+2y(j-1)+3y(j-2)+y(j-3)  (j >= 8)",
           all(N0[j] == y[j] + 2 * y[j - 1] + 3 * y[j - 2] + y[j - 3] for j in range(8, J + 1)))
    report("G(j+1;2) = y(j)+2y(j-1)+y(j-2)  (j >= 7)",
           all(G[j + 1] == y[j] + 2 * y[j - 1] + y[j - 2] for j in range(7, J + 1)))
    report("bipartite(j+1;2) = y(j-1)+y(j-2)  (j >= 7)",
           all(Bip[j + 1] == y[j - 1] + y[j - 2] for j in range(7, J + 1)))
    report("the five relations between the numbers of sequences of each type at j and j+1  (j >= 5)",
           all(c(j + 1, "I") == c(j, "III_1") + c(j, "III_3") and c(j + 1, "II") == c(j, "I")
               and c(j + 1, "III_1") == c(j, "III_3") and c(j + 1, "III_2") == c(j, "III_1")
               and c(j + 1, "III_3") == c(j, "II") + c(j, "III_2") for j in range(5, J)))
    report("B(j+1;2) = #I(j)  and  G(j+1;2) = #I(j) + #III_1(j) + #III_3(j)  (j >= 5)",
           all(Bip[j + 1] == c(j, "I") and G[j + 1] == c(j, "I") + c(j, "III_1") + c(j, "III_3")
               for j in range(5, J + 1)))

    # independent values
    small = {n: brute(n, 2) for n in range(1, NB + 1)}
    report("G(n;2) and the bipartite counts from the automaton agree with plain search, n <= %d" % NB,
           all(small[n] == (G[n], Bip[n]) for n in range(2, NB + 1)))
    Gdata = read_table("Gnx_moriyama.txt")
    ns = [n for n in Gdata if n <= J + 1 and len(Gdata[n]) >= 2]
    report("G(n;2) agrees with Gnx_moriyama.txt for %d values of n" % len(ns), ns and all(Gdata[n][1] == G[n] for n in ns))
    Bdata = {}
    try:
        for line in open("Bnx.txt"):
            p = line.split()
            if len(p) == 4 and p[0].isdigit() and p[1] == "2":
                Bdata[int(p[0])] = (int(p[2]), int(p[3]))
    except OSError:
        pass
    ns = [n for n in Bdata if n <= J + 1]
    report("G(n;2) and the bipartite counts agree with Bnx.txt (enum_bip) for %d values of n" % len(ns),
           ns and all(Bdata[n] == (G[n], Bip[n]) for n in ns))

    G[1] = 0
    report("G(n;2) = 2G(n-3;2) + G(n-4;2) for 6 <= n <= %d" % (J + 1),
           all(G[n] == 2 * G[n - 3] + G[n - 4] for n in range(6, J + 2)))
    report("the same recurrence for the bipartite counts, 8 <= n <= %d" % (J + 1),
           all(Bip[n] == 2 * Bip[n - 3] + Bip[n - 4] for n in range(8, J + 2)))
    report("N°_2(m) = 2N°_2(m-3) + N°_2(m-4) for 4 <= m <= %d" % J,
           all(N0[m] == 2 * N0[m - 3] + N0[m - 4] for m in range(4, J + 1)))
    Bip[1] = 0
    report("G(n;2) = B(n;2) + B(n+1;2) for 4 <= n <= %d" % J,
           all(G[n] == Bip[n] + Bip[n + 1] for n in range(4, J + 1)))

    pcounts, N, _, _, ok_pm, _, ok_pr = run(J, False)
    report("cycles allowed: extensions I -> II -> III -> I, III", ok_pm and ok_pr)
    z = {j: pcounts[j].get("III", 0) for j in range(5, J + 1)}
    report("N_2(j) = z(j)+z(j-1)+z(j-2) and z(j) = z(j-1)+z(j-3)  (j >= 8)",
           all(N[j] == z[j] + z[j - 1] + z[j - 2] and z[j] == z[j - 1] + z[j - 3] for j in range(8, J + 1)))
    report("N_2(m) = N_2(m-1) + N_2(m-3) for 4 <= m <= %d" % J,
           all(N[m] == N[m - 1] + N[m - 3] for m in range(4, J + 1)))

    # the root lambda of t^4 = 2t + 1 and the two-sided bound
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid ** 4 < 2 * mid + 1 else (lo, mid)
    lam = lo
    ratios = [G[n] / lam ** n for n in range(2, J + 2)]
    print("lambda = %.6f;  G(n;2)/lambda^n lies between %.4f and %.4f for 2 <= n <= %d"
          % (lam, min(ratios), max(ratios), J + 1))
    print("positive values needed for the two-sided bounds: G(n;2), 2 <= n <= 5:", [G[n] for n in range(2, 6)],
          "  B(n;2), 8 <= n <= 11:", [Bip[n] for n in range(8, 12)])
    print("table of the paper (n = 1..13):")
    print("  G(n;2)  ", [G[n] for n in range(1, 14)])
    print("  B(n;2)  ", [Bip[n] for n in range(1, 14)])
    print("  N°_2(n) ", [N0[m] for m in range(1, 14)])
    print("  N_2(n)  ", [N[m] for m in range(1, 14)])
    print("numbers of sequences of the types I, II, III_1, III_2, III_3 for j = 5, ..., 9:",
          [[c(j, t) for t in ("I", "II", "III_1", "III_2", "III_3")] for j in range(5, 10)])
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
