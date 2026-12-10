#!/usr/bin/env python3
"""
mcgill_ollis.py -- compares the search tree of McGill and Ollis with the
sequences of the paper: the lemma on the nodes of the search tree in the
subsection "Local configurations and the transfer matrix", the example and
the remark that follow it, and the statement about the 10 x 10 matrix in the
subsection "First entry 2".

Reference: J. McGill and M. A. Ollis, On the asymptotic growth of bipartite
graceful permutations, Discrete Math. 342 (2019) 793-799, Sections 2 and 3.
There the labels are 0, ..., n-1 with n a variable, a label i is a small
element and a label n-i is a large element.  Below ('S', i) stands for the
small element i and ('L', i) for the large element n-i.

The program checks four things.

1. Lemma on the nodes of the search tree.  For the first entries
   a = 1, ..., AMAX and all levels j <= JMAX, the search tree for the first
   entry a is built from its three rules (new partial permutation of two
   unused elements; append an unused element to an end; join two partial
   permutations; a stays at an end).  Independently, the sequences in
   A°_j({a+1}, {}) are enumerated from their definition.  Reading off
   a_k = u + 1 from the adjacent pair u, n-i with u + i = k maps the nodes
   at level j bijectively onto these sequences.

2. Remark after the lemma.  The nodes at level n-1 that consist of a single
   partial permutation without gaps are counted and compared with B(n; a+1),
   which is obtained by enumerating the bipartite graceful permutations
   directly (n <= NBRUTE) and from the file Bnx.txt (larger n, if the file
   is present).  The two numbers agree for all n >= 2(a+1).  The smaller n
   for which they differ are printed.

3. Example after the lemma.  The node {(2, n-1, 0, n-2), (1, n-3)} of
   Example 2.1 of McGill and Ollis is the sequence s = (1,1,3,2) for x = 3,
   and its children are the extensions of s by the two elements of
   U(s; {3}, {}) = {2, 4}.

4. First entry 2.  The 10 x 10 matrix M printed in Section 3 of McGill and
   Ollis for a = 1 is, up to the order of its rows and columns, the matrix
   [[0, P_2], [P_2, 0]] of the paper.  Both have the characteristic
   polynomial t^2 (t^4 - 2t - 1)(t^4 + 2t - 1).  The types 9 and 10 of
   McGill and Ollis (the bipartite graceful permutations) go to type I.
   With u the unit vector of the node at level 1, the entries of M^(j-1) u
   add up to N°_2(j), the third row of Table 1 of the paper.

usage:  python3 mcgill_ollis.py [AMAX [JMAX [NBRUTE]]]   (defaults 5, 12, 13)
"""
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


# ----------------------------------------------------------------------
# the sequences of the paper, straight from the definitions
# ----------------------------------------------------------------------
def acyclic_seqs(x, J):
    """levels[j] = the set A°_j({x}, {}): sequences (a_1, ..., a_j) with
    1 <= a_k <= k, b_k = k + 1 - a_k, no value more than twice among the a_k
    or among the b_k, the value x at most once among the a_k, and no cycle
    in the graph H(s) with the edges r_{a_k} c_{b_k}."""
    levels = [{()}]
    for j in range(J):
        nxt = set()
        for s in levels[-1]:
            mu, nu, parent = {}, {}, {}

            def find(v):
                while parent.get(v, v) != v:
                    v = parent[v]
                return v

            for k, a in enumerate(s, start=1):
                b = k + 1 - a
                mu[a] = mu.get(a, 0) + 1
                nu[b] = nu.get(b, 0) + 1
                parent[find(("r", a))] = find(("c", b))
            for a in range(1, j + 2):
                b = j + 2 - a
                if mu.get(a, 0) + 1 > (1 if a == x else 2):
                    continue
                if nu.get(b, 0) + 1 > 2:
                    continue
                if find(("r", a)) == find(("c", b)):
                    continue  # the new edge would close a cycle
                nxt.add(s + (a,))
        levels.append(nxt)
    return levels


def extensions_respecting(s, x):
    """U(s; {x}, {}) for an admissible sequence s (cycles are not excluded)."""
    j = len(s)
    mu, nu = {}, {}
    for k, a in enumerate(s, start=1):
        mu[a] = mu.get(a, 0) + 1
        nu[k + 1 - a] = nu.get(k + 1 - a, 0) + 1
    return {a for a in range(1, j + 2)
            if mu.get(a, 0) <= (0 if a == x else 1) and nu.get(j + 2 - a, 0) <= 1}


# ----------------------------------------------------------------------
# the search tree of McGill and Ollis, from the three rules of their Section 2
# ----------------------------------------------------------------------
def canon(pp):
    """a partial permutation is not distinguished from its reversal"""
    return min(pp, tuple(reversed(pp)))


def children(node, level, a):
    """the children of a node at the given level of the tree for the first
    entry a; the new difference is n - (level + 1)"""
    A = ("S", a)
    k = level + 1
    where = {}
    for pp in node:
        for idx, e in enumerate(pp):
            where[e] = (pp, idx)

    def end_ok(e):
        pp, idx = where[e]
        if idx not in (0, len(pp) - 1):
            return False
        if e == A and len(pp) >= 2:
            return False  # a has to stay at an end of its partial permutation
        return True

    def ending_in(e):
        pp, idx = where[e]
        return pp if idx == len(pp) - 1 else tuple(reversed(pp))

    out = set()
    for u in range(k):
        i = k - u  # (n - i) - u = n - k
        e1, e2 = ("S", u), ("L", i)
        u1, u2 = e1 in where, e2 in where
        if not u1 and not u2:  # rule 1: a new partial permutation
            child = set(node) | {canon((e1, e2))}
        elif u1 and not u2:  # rule 2: append an unused element
            if not end_ok(e1):
                continue
            child = (set(node) - {where[e1][0]}) | {canon(ending_in(e1) + (e2,))}
        elif u2 and not u1:
            if not end_ok(e2):
                continue
            child = (set(node) - {where[e2][0]}) | {canon(ending_in(e2) + (e1,))}
        else:  # rule 3: join two different partial permutations
            if where[e1][0] == where[e2][0]:
                continue
            if not (end_ok(e1) and end_ok(e2)):
                continue
            joined = ending_in(e1) + tuple(reversed(ending_in(e2)))
            child = (set(node) - {where[e1][0], where[e2][0]}) | {canon(joined)}
        out.add(frozenset(child))
    return out


def mo_tree(a, J):
    """levels[l] = the set of nodes at level l; the root is {(a)}"""
    levels = [{frozenset({(("S", a),)})}]
    for level in range(J):
        nxt = set()
        for node in levels[-1]:
            nxt |= children(node, level, a)
        levels.append(nxt)
    return levels


def node_to_seq(node, j):
    """a_k = u + 1 for the adjacent pair u, n-i with u + i = k"""
    s = [None] * (j + 1)
    for pp in node:
        for p, q in zip(pp, pp[1:]):
            assert {p[0], q[0]} == {"S", "L"}, "two small or two large elements are adjacent"
            small, large = (p, q) if p[0] == "S" else (q, p)
            k = small[1] + large[1]
            assert s[k] is None, "a difference occurs twice"
            s[k] = small[1] + 1
    assert all(v is not None for v in s[1:]), "a difference is missing"
    return tuple(s[1:])


def single_without_gaps(node):
    """one partial permutation, and no gaps in the small or the large elements"""
    if len(node) != 1:
        return False
    (pp,) = node
    small = sorted(e[1] for e in pp if e[0] == "S")
    large = sorted(e[1] for e in pp if e[0] == "L")
    return small == list(range(len(small))) and large == list(range(1, len(large) + 1))


# ----------------------------------------------------------------------
# bipartite graceful permutations by direct enumeration
# ----------------------------------------------------------------------
def bipartite_count(n, x):
    """B(n; x): graceful permutations of [n] with first entry x such that
    every lower end of an edge is smaller than every upper end"""
    if x > n:
        return 0
    used = [False] * (n + 1)
    dused = [False] * n
    perm = [x]
    used[x] = True
    count = 0

    def rec():
        nonlocal count
        if len(perm) == n:
            lows = [min(p, q) for p, q in zip(perm, perm[1:])]
            highs = [max(p, q) for p, q in zip(perm, perm[1:])]
            if not lows or max(lows) < min(highs):
                count += 1
            return
        last = perm[-1]
        for v in range(1, n + 1):
            d = abs(v - last)
            if not used[v] and not dused[d]:
                used[v] = dused[d] = True
                perm.append(v)
                rec()
                perm.pop()
                used[v] = dused[d] = False

    rec()
    return count


def read_bnx():
    """Bnx.txt: rows 'n x G(n;x) B(n;x)' -> {(n, x): B(n;x)}"""
    d = {}
    try:
        for line in open(os.path.join(HERE, "Bnx.txt")):
            p = line.split()
            if len(p) == 4 and p[0].isdigit():
                d[(int(p[0]), int(p[1]))] = int(p[3])
    except OSError:
        pass
    return d


# ----------------------------------------------------------------------
# matrices
# ----------------------------------------------------------------------
# the matrix printed in Section 3 of McGill and Ollis for a = 1; the entry in
# row r and column c is 1 if a node of type c has a child of type r
MO_MATRIX = [
    [0, 0, 0, 0, 1, 0, 0, 1, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    [0, 0, 1, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0],
    [0, 1, 0, 0, 0, 1, 0, 0, 0, 0],
]
# the matrix P_2 of the paper; rows and columns: I, II, III_1, III_2, III_3
P2 = [
    [0, 0, 1, 0, 1],
    [1, 0, 0, 0, 0],
    [0, 0, 0, 0, 1],
    [0, 0, 1, 0, 0],
    [0, 1, 0, 1, 0],
]
TYPES = ["I", "II", "III_1", "III_2", "III_3"]
# the row of N°_2(n), n = 1, ..., 13, in Table 1 of the paper
TABLE_NACYC_2 = [1, 2, 3, 3, 5, 8, 9, 13, 21, 26, 35, 55, 73]


def charpoly(A):
    """coefficients of det(tI - A), highest power first (Faddeev-LeVerrier, exact)"""
    n = len(A)
    Af = [[Fraction(v) for v in row] for row in A]
    Mk = [[Fraction(0)] * n for _ in range(n)]
    c = [Fraction(1)]
    for k in range(1, n + 1):
        AM = [[sum(Af[i][t] * Mk[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        Mk = [[AM[i][j] + (c[-1] if i == j else 0) for j in range(n)] for i in range(n)]
        AMk = [[sum(Af[i][t] * Mk[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        c.append(-sum(AMk[i][i] for i in range(n)) / k)
    assert all(v.denominator == 1 for v in c)
    return [int(v) for v in c]


def polymul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def reorderings(A, B):
    """all permutations sigma with A[i][j] == B[sigma(i)][sigma(j)]"""
    n = len(A)
    deg = lambda X, i: (sum(X[i]), sum(X[r][i] for r in range(n)))  # noqa: E731
    found = []

    def rec(i, sigma, used):
        if i == n:
            found.append(tuple(sigma))
            return
        for v in range(n):
            if v in used or deg(A, i) != deg(B, v) or A[i][i] != B[v][v]:
                continue
            if all(A[i][t] == B[v][sigma[t]] and A[t][i] == B[sigma[t]][v] for t in range(i)):
                rec(i + 1, sigma + [v], used | {v})

    rec(0, [], set())
    return found


# ----------------------------------------------------------------------
def main():
    args = [int(t) for t in sys.argv[1:]]
    AMAX = args[0] if len(args) > 0 else 5
    JMAX = args[1] if len(args) > 1 else 12
    NBRUTE = args[2] if len(args) > 2 else 13

    print("1. Nodes of the search tree and sequences without cycles, levels 0..%d" % JMAX)
    trees = {}
    for a in range(1, AMAX + 1):
        x = a + 1
        tree = mo_tree(a, JMAX)
        seqs = acyclic_seqs(x, JMAX)
        trees[a] = tree
        for j in range(JMAX + 1):
            images = {node_to_seq(node, j) for node in tree[j]}
            assert len(images) == len(tree[j]), "two nodes give the same sequence"
            assert images == seqs[j], "nodes and sequences differ (a=%d, level %d)" % (a, j)
        print("   a = %d, x = %d: %s" % (a, x, " ".join(str(len(level)) for level in tree)))
    print("   the nodes at level j correspond bijectively to A°_j({a+1}, {}) in all cases")

    print("2. Nodes with a single partial permutation without gaps, and B(n; x)")
    bnx = read_bnx()
    for a in range(1, AMAX + 1):
        x = a + 1
        differ, equal_from_2x = [], []
        for n in range(2, JMAX + 2):
            nodes = sum(1 for node in trees[a][n - 1] if single_without_gaps(node))
            values = []
            if n <= NBRUTE:
                values.append(bipartite_count(n, x))
            if (n, x) in bnx:
                values.append(bnx[(n, x)])
            assert len(set(values)) <= 1, "enumeration and Bnx.txt differ"
            if not values:
                continue
            if nodes != values[0]:
                assert n < 2 * x, "the numbers differ for some n >= 2x (x=%d, n=%d)" % (x, n)
                differ.append("n=%d (%d nodes, B=%d)" % (n, nodes, values[0]))
            elif n >= 2 * x:
                equal_from_2x.append(n)
        span = "n = %d..%d" % (equal_from_2x[0], equal_from_2x[-1]) if equal_from_2x else "no n >= 2x compared"
        print("   x = %d: equal for %s; different for %s"
              % (x, span, ", ".join(differ) if differ else "no n"))

    print("3. The node of Example 2.1 of McGill and Ollis")
    node = frozenset({canon((("S", 2), ("L", 1), ("S", 0), ("L", 2))), canon((("S", 1), ("L", 3)))})
    tree2 = trees[2] if 2 in trees else mo_tree(2, 5)
    assert node in tree2[4]
    s = node_to_seq(node, 4)
    assert s == (1, 1, 3, 2)
    kids = sorted(node_to_seq(child, 5) for child in children(node, 4, 2))
    exts = extensions_respecting(s, 3)
    assert exts == {2, 4} and kids == sorted(s + (a,) for a in exts)
    their = {frozenset({canon((("S", 2), ("L", 1), ("S", 0), ("L", 2))), canon((("L", 4), ("S", 1), ("L", 3)))}),
             frozenset({canon((("S", 2), ("L", 1), ("S", 0), ("L", 2), ("S", 3))), canon((("S", 1), ("L", 3)))})}
    assert children(node, 4, 2) == their, "the children differ from those listed in Example 2.1"
    print("   node {(2,n-1,0,n-2),(1,n-3)} <-> s = %s; children <-> %s; U(s;{3},{}) = %s"
          % (s, kids, sorted(exts)))

    print("4. The matrix of McGill and Ollis for a = 1 and the matrix of the paper for x = 2")
    P = [[0] * 10 for _ in range(10)]
    for r in range(5):
        for c in range(5):
            P[r][5 + c] = P2[r][c]
            P[5 + r][c] = P2[r][c]
    target = polymul(polymul([1, 0, 0], [1, 0, 0, -2, -1]), [1, 0, 0, 2, -1])
    assert charpoly(MO_MATRIX) == charpoly(P) == target
    assert charpoly(P2) == polymul([1, 0], [1, 0, 0, -2, -1])
    print("   both characteristic polynomials are t^2 (t^4 - 2t - 1)(t^4 + 2t - 1); that of P_2 is t (t^4 - 2t - 1)")
    orders = reorderings(MO_MATRIX, P)
    assert orders, "the two matrices are not the same up to the order of rows and columns"
    names = ["%s (block %d)" % (t, blk) for blk in (1, 2) for t in TYPES]
    for sigma in orders:
        assert {sigma[8] % 5, sigma[9] % 5} == {0} and sigma[8] != sigma[9], "types 9, 10 do not go to type I"
    print("   %d reordering(s) turn the matrix of McGill and Ollis into [[0,P_2],[P_2,0]]; one of them:" % len(orders))
    print("   " + ", ".join("%d -> %s" % (i + 1, names[orders[0][i]]) for i in range(10)))
    v = [1] + [0] * 9
    sums = []
    for _ in range(len(TABLE_NACYC_2)):
        sums.append(sum(v))
        v = [sum(MO_MATRIX[i][j] * v[j] for j in range(10)) for i in range(10)]
    assert sums == TABLE_NACYC_2
    upto = min(JMAX, len(TABLE_NACYC_2))
    if 1 in trees:
        assert [len(level) for level in trees[1][1:upto + 1]] == TABLE_NACYC_2[:upto]
    print("   sums of the entries of M^(j-1) u, j = 1..%d: %s  (= N°_2(j), Table 1)"
          % (len(sums), " ".join(map(str, sums))))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
