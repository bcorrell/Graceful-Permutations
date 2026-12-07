#!/usr/bin/env python3
"""Extracts the numbers used in Section 6 of the paper from the data set

    M. Moriyama, Endpoint-resolved counts of graceful permutations of paths,
    n = 5 to 71, Zenodo, 2026, doi:10.5281/zenodo.23801688  (CC BY 4.0),
    mirrored at https://github.com/Moriyamax/graceful-path-endpoints (data/).

usage:  python3 -I moriyama_extract.py  graceful_counts_n5_71.tsv \
                 graceful_endpoint_counts.csv  [OUTDIR]

Writes  G_60_71_moriyama.txt  (lines "n G(n)", 60 <= n <= 71)  and
        Gnx_moriyama.txt      (lines "n G(n;1) G(n;2) ... G(n;min(n,20))",
                               5 <= n <= 71; G(n;x) = number of graceful
                               permutations of [n] with first entry x)
into OUTDIR (default: the directory of this script), and prints some checks:
agreement with b006967.txt for n <= 59, the end-entry inequalities of
Gvozdjak (Proposition 4 of the paper) for all pairs of end entries that
occur, and the numbers B(n) of bipartite graceful permutations.

The data set labels the entries 0, ..., n-1; the paper uses 1, ..., n.
The input files are only parsed as text.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    tsv, epcsv = sys.argv[1], sys.argv[2]
    outdir = sys.argv[3] if len(sys.argv) > 3 else HERE
    G = {}
    with open(tsv, newline="") as f:
        for i, row in enumerate(csv.reader(f, delimiter="\t")):
            if i:
                G[int(row[0])] = int(row[1])
    B = {}
    for line in open(os.path.join(HERE, "b006967.txt")):
        p = line.split()
        if len(p) == 2:
            B[int(p[0])] = int(p[1])
    print("G(n) agrees with b006967.txt for 5 <= n <= 59:", all(G[n] == B[n] for n in range(5, 60)))
    E = {}
    with open(epcsv, newline="") as f:
        for i, row in enumerate(csv.reader(f)):
            if i:
                n, a, b, c = (int(t) for t in row[:4])
                E.setdefault(n, {})[(a + 1, b + 1)] = c          # labels 1..n
    print("end-entry tables for n =", min(E), "..", max(E),
          "; sums equal G(n):", all(sum(E[n].values()) == G[n] for n in E))

    def allowed(n, v, w):
        return (v != w and 2 * abs(v - w) <= n and 2 * abs(v + w - (n + 1)) <= n - 1
                and (abs(v - w) - n // 2) % 2 == 0)
    occurring = [(n, v, w) for n in E for (v, w), c in E[n].items() if c]
    print("pairs of end entries that occur:", len(occurring),
          "; all satisfy the inequalities and the parity condition:",
          all(allowed(n, v, w) for n, v, w in occurring))
    missing = [(n, v, w) for n in E for v in range(1, n + 1) for w in range(1, n + 1)
               if allowed(n, v, w) and not E[n].get((v, w), 0)]
    print("pairs satisfying the three conditions that do not occur:", len(missing))
    bip = []
    for n in sorted(E):
        s = 0
        for (v, w), c in E[n].items():
            if (n % 2 == 0 and 2 * abs(v - w) == n) or (n % 2 == 1 and 2 * (v + w) in (n + 3, 3 * n + 1)):
                s += c
        bip.append(s)
    print("sum of G(n;v,w) over the pairs of the lemma on bipartite end entries, n = 5..16:", bip[:12])
    with open(os.path.join(outdir, "G_60_71_moriyama.txt"), "w") as f:
        for n in range(60, 72):
            f.write(f"{n} {G[n]}\n")
    with open(os.path.join(outdir, "Gnx_moriyama.txt"), "w") as f:
        for n in sorted(E):
            row = [sum(c for (v, w), c in E[n].items() if v == x) for x in range(1, min(n, 20) + 1)]
            f.write(str(n) + " " + " ".join(map(str, row)) + "\n")
    print("written: G_60_71_moriyama.txt, Gnx_moriyama.txt")


if __name__ == "__main__":
    main()
