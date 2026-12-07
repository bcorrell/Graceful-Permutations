// Exact count N(j) of admissible sequences (a_1..a_j), 1<=a_k<=k,
// with no value used more than twice among the a_k and no value used
// more than twice among the b_k = k+1-a_k.
//
// State = (row profile, column profile).  A profile is (u, tail) where the
// values 1..u have multiplicity 2 and tail is the base-3 word of the
// multiplicities of u+1, u+2, ... (tail digit 0 is != 2).
//
// Options:  relaxed_dp JMAX [XCAP]
//   XCAP > 0 : row XCAP has capacity 1 (vertex XCAP is an end-vertex).
//
// Output per k: N(k), max number of extensions of a sequence of length k-1,
// number of states.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned __int128 u128;
typedef unsigned long long u64;

struct Prof { int u; u64 t; };  // t = sum tail[i]*3^i

static u64 P3[41];

static inline int digit(u64 t, int i) { return (i >= 40) ? 0 : (int)((t / P3[i]) % 3); }
static inline int mult(const Prof &p, int v) {
    if (v <= p.u) return 2;
    return digit(p.t, v - p.u - 1);
}
static inline Prof addv(Prof p, int v) {
    int i = v - p.u - 1;
    if (i >= 40) { fprintf(stderr, "tail overflow\n"); exit(1); }
    p.t += P3[i];
    while (p.t % 3 == 2) { p.t /= 3; p.u++; }
    return p;
}
static inline u64 pack(const Prof &a, const Prof &b, u64 &hi) {
    // key = (a.u, a.t, b.u, b.t) -> two words
    hi = ((u64)a.u << 32) | (u64)b.u;
    return 0;
}
struct Key { u64 ta, tb; unsigned ua, ub;
    bool operator==(const Key &o) const { return ta==o.ta && tb==o.tb && ua==o.ua && ub==o.ub; } };
struct KH { size_t operator()(const Key &k) const {
    u64 h = k.ta * 0x9E3779B97F4A7C15ULL;
    h ^= (k.tb + 0x7F4A7C15ULL + (h<<6) + (h>>2)) * 0xC2B2AE3D27D4EB4FULL;
    h ^= ((u64)k.ua << 32 | k.ub) * 0x165667B19E3779F9ULL;
    h ^= h >> 29;
    return (size_t)h; } };

static string to_s(u128 x) {
    if (x == 0) return "0";
    string s;
    while (x) { s.push_back('0' + (int)(x % 10)); x /= 10; }
    reverse(s.begin(), s.end());
    return s;
}

int main(int argc, char **argv) {
    int jmax = argc > 1 ? atoi(argv[1]) : 30;
    int xcap = argc > 2 ? atoi(argv[2]) : 0;
    P3[0] = 1;
    for (int i = 1; i <= 40; i++) P3[i] = P3[i-1] * 3;
    unordered_map<Key, u128, KH> cur, nxt;
    cur[Key{0,0,0,0}] = 1;
    for (int k = 1; k <= jmax; k++) {
        nxt.clear();
        nxt.reserve(cur.size() * 2);
        int maxext = 0;
        for (auto &kv : cur) {
            Prof A{(int)kv.first.ua, kv.first.ta}, B{(int)kv.first.ub, kv.first.tb};
            u128 w = kv.second;
            int ext = 0;
            for (int a = A.u + 1; a <= k; a++) {
                int cap = (xcap > 0 && a == xcap) ? 1 : 2;
                if (mult(A, a) >= cap) continue;
                int b = k + 1 - a;
                if (b <= B.u) break;            // larger a -> smaller b, stays blocked? no: smaller b is more blocked
                if (mult(B, b) >= 2) continue;
                ext++;
                Prof A2 = addv(A, a), B2 = addv(B, b);
                if (cap == 1) A2 = addv(A2, a);   // a capped row is stored as "full" after one use
                nxt[Key{A2.t, B2.t, (unsigned)A2.u, (unsigned)B2.u}] += w;
            }
            maxext = max(maxext, ext);
        }
        u128 tot = 0;
        for (auto &kv : nxt) tot += kv.second;
        printf("%d %s %d %zu\n", k, to_s(tot).c_str(), maxext, nxt.size());
        fflush(stdout);
        cur.swap(nxt);
    }
    return 0;
}
