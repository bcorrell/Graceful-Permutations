// Enumerate graceful permutations of [n] by placing the edges of lengths
// n-1, n-2, ..., 1 one at a time (as in Adamaszek's algorithm): the partial
// structure must stay a linear forest.  Counts edge sets; G(n) = 2 * count.
//
//   enum N [X]      X>0: vertex X must be an end-vertex (then count = G(n;X)).
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;

static int n, X;
static int deg_[130], oth[130];   // oth[v]: other end of v's path (v itself if isolated)
static u64 cnt;

static void rec(int d) {
    if (d == 0) { cnt++; return; }
    for (int lo = 1; lo + d <= n; lo++) {
        int hi = lo + d;
        int caplo = (lo == X) ? 1 : 2, caphi = (hi == X) ? 1 : 2;
        if (deg_[lo] >= caplo || deg_[hi] >= caphi) continue;
        if (oth[lo] == hi) continue;            // would close a cycle
        int a = oth[lo], b = oth[hi];
        int sa = oth[a], sb = oth[b];
        deg_[lo]++; deg_[hi]++;
        oth[a] = b; oth[b] = a;
        rec(d - 1);
        oth[a] = sa; oth[b] = sb;
        deg_[lo]--; deg_[hi]--;
    }
}

int main(int argc, char **argv) {
    n = atoi(argv[1]);
    X = argc > 2 ? atoi(argv[2]) : 0;
    for (int v = 1; v <= n; v++) { deg_[v] = 0; oth[v] = v; }
    cnt = 0;
    if (n == 1) { printf("1 1\n"); return 0; }
    rec(n - 1);
    if (X > 0) printf("%d %d %llu\n", n, X, cnt);       // = G(n;X)
    else printf("%d %llu\n", n, 2 * cnt);               // = G(n)
    return 0;
}
