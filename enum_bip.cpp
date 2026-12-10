// enum_bip.cpp -- direct enumeration of graceful permutations, counting the
// bipartite ones separately.
//
// The edges of lengths n-1, n-2, ..., 1 are placed one at a time (as in
// enum.cpp); a partial structure is kept only if every vertex has degree at
// most two and no cycle has been closed.  After n-1 edges the structure is a
// Hamiltonian path, that is, a graceful permutation up to reversal.  It is
// bipartite (an alpha-labeling) if the largest lower end of an edge is smaller
// than the smallest upper end.
//
//   ./enum_bip N        prints  N 0 G(N) B(N)
//                       (all graceful permutations, both directions counted)
//   ./enum_bip N X      prints  N X G(N;X) B(N;X)
//                       (first entry X)
//   ./enum_bip N X b    as above, but only bipartite permutations are
//                       enumerated (faster); the third number is then 0.
//
// compile:  g++ -O2 -o enum_bip enum_bip.cpp
#include <algorithm>
#include <cstdio>
#include <cstdlib>
typedef unsigned long long u64;

static int n, X;
static bool only_bip;
static int deg_[200], oth[200];   // oth[v] = other end of the path that ends at v
static u64 cnt, bcnt;

static void rec(int d, int maxlo, int minhi) {
    if (d == 0) {
        cnt++;
        if (maxlo < minhi) bcnt++;
        return;
    }
    for (int lo = 1; lo + d <= n; lo++) {
        int hi = lo + d;
        int caplo = (lo == X) ? 1 : 2, caphi = (hi == X) ? 1 : 2;
        if (deg_[lo] >= caplo || deg_[hi] >= caphi) continue;
        if (oth[lo] == hi) continue;                 // would close a cycle
        int nlo = std::max(maxlo, lo), nhi = std::min(minhi, hi);
        if (only_bip && nlo >= nhi) continue;
        int a = oth[lo], b = oth[hi];
        int sa = oth[a], sb = oth[b];
        deg_[lo]++; deg_[hi]++;
        oth[a] = b; oth[b] = a;
        rec(d - 1, nlo, nhi);
        oth[a] = sa; oth[b] = sb;
        deg_[lo]--; deg_[hi]--;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: enum_bip N [X [b]]\n"); return 1; }
    n = atoi(argv[1]);
    X = (argc > 2) ? atoi(argv[2]) : 0;
    only_bip = (argc > 3);
    for (int v = 0; v <= n + 1; v++) { deg_[v] = 0; oth[v] = v; }
    cnt = bcnt = 0;
    if (n >= 2) rec(n - 1, 0, n + 1); else if (n == 1 && X <= 1) cnt = bcnt = 1;
    // without a prescribed first entry every path is found once, but it gives
    // two permutations
    u64 f = (X == 0 && n >= 2) ? 2 : 1;
    printf("%d %d %llu %llu\n", n, X, only_bip ? 0ULL : f * cnt, f * bcnt);
    return 0;
}
