#!/usr/bin/env python3
"""
figure_data.py -- writes the TikZ picture of the figure "quotients against
sqrt(n)" of the computational section to standard output.

Plotted against sqrt(m), resp. sqrt(n):
  * the quotients N(m)/N(m-1), 2 <= m <= 60                     (N_60.txt);
  * the geometric means rho(n) = (G(n+2)/G(n-2))^(1/4), 3 <= n <= 69
    (b006967.txt for n <= 59, G_60_71_moriyama.txt for 60 <= n <= 71); the
    means with n >= 58, which involve the values of Moriyama, get another mark;
  * the proved bound 1 + floor(sqrt(m-1)) for N(m)/N(m-1), 2 <= m <= 60;
  * the two lines 0.559 sqrt(m) + 0.931 and 0.559 sqrt(n) + 0.451.

usage:  python3 figure_data.py > figure.tex
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(fn):
    d = {}
    for line in open(os.path.join(HERE, fn)):
        p = line.split()
        if len(p) >= 2 and p[0].isdigit():
            d[int(p[0])] = int(p[1])
    return d


G = load("b006967.txt")
G.update(load("G_60_71_moriyama.txt"))
N = load("N_60.txt")
N[0] = 1

quot = [(math.sqrt(m), N[m] / N[m - 1]) for m in range(2, 61)]
rho = {n: (G[n + 2] / G[n - 2]) ** 0.25 for n in range(3, 70)}
rho_fit = [(math.sqrt(n), rho[n]) for n in range(3, 58)]
rho_new = [(math.sqrt(n), rho[n]) for n in range(58, 70)]
steps = []                                    # the bound 1 + floor(sqrt(m-1)) is g+1 for g^2 < m <= (g+1)^2
g = 1
while g * g + 1 <= 60:
    steps.append((math.sqrt(g * g + 1), math.sqrt(min((g + 1) ** 2, 60)), g + 1))
    g += 1


def pairs(pts, per_line=6):
    items = ["%.4f/%.4f" % p for p in pts]
    lines = [", ".join(items[i:i + per_line]) for i in range(0, len(items), per_line)]
    return ",\n    ".join(lines)


X0, X1, Y0, Y1 = 1.2, 8.6, 1.0, 8.5
print(r"\begin{tikzpicture}[x=1.6cm,y=0.9cm]")
print(r"  \draw (%.1f,%.1f) -- (%.1f,%.1f);" % (X0, Y0, X1, Y0))
print(r"  \draw (%.1f,%.1f) -- (%.1f,%.1f);" % (X0, Y0, X0, Y1))
print(r"  \foreach \n in {4,9,16,25,36,49,64}")
print(r"    \draw ({sqrt(\n)},%.1f) -- ++(0,-3pt) node[below,font=\scriptsize] {$\n$};" % Y0)
print(r"  \foreach \y in {1,...,8}")
print(r"    \draw (%.1f,\y) -- ++(-3pt,0) node[left,font=\scriptsize] {$\y$};" % X0)
print(r"  \node[font=\footnotesize] at (4.9,-0.05) {$m$, $n$ (square-root scale)};")
print(r"  % the bound 1+floor(sqrt(m-1)), 2 <= m <= 60")
print(r"  \foreach \a/\b/\y in {%s}" % ", ".join("%.4f/%.4f/%d" % s for s in steps))
print(r"    \draw[gray!70,line width=1.6pt] (\a,\y) -- (\b,\y);")
print(r"  % the lines 0.559 sqrt(m) + 0.931 and 0.559 sqrt(n) + 0.451")
for c in (0.931, 0.451):
    print(r"  \draw[gray,line width=0.5pt] (1.3,%.4f) -- (8.5,%.4f);" % (0.559 * 1.3 + c, 0.559 * 8.5 + c))
print(r"  % N(m)/N(m-1), 2 <= m <= 60")
print(r"  \foreach \x/\y in {%s}" % pairs(quot))
print(r"    \fill (\x,\y) circle (1.2pt);")
print(r"  % rho(n), 3 <= n <= 57")
print(r"  \foreach \x/\y in {%s}" % pairs(rho_fit))
print(r"    \draw[fill=white,line width=0.4pt] (\x,\y) circle (1.2pt);")
print(r"  % rho(n), 58 <= n <= 69")
print(r"  \foreach \x/\y in {%s}" % pairs(rho_new))
print(r"    \draw[fill=white,line width=0.4pt] (\x,\y) +(-1.2pt,-1.2pt) rectangle +(1.2pt,1.2pt);")
print(r"  \node[font=\footnotesize,rotate=90] at (0.62,4.75) {quotient};")
print(r"  \node[font=\footnotesize,anchor=south east] at (6.75,4.95) {$N(m)/N(m-1)$};")
print(r"  \node[font=\footnotesize,anchor=north west] at (5.75,3.5) {$\rho(n)$};")
print(r"  \node[font=\footnotesize,anchor=south east] at (4.95,6.2) {$1+\lfloor\sqrt{m-1}\rfloor$};")
print(r"\end{tikzpicture}")
