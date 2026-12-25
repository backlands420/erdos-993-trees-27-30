#!/usr/bin/env python3
"""Certificate checker for the non-log-concave trees listed by a993.

For each line "caseX parents p0 p1 ... | poly c0 c1 ..." it checks:
  1. the parent array is a tree on n vertices (n-1 edges, connected);
  2. the independence polynomial, recomputed here by the recursion
     I(G) = I(G - v) + x * I(G - N[v])  on vertex bitmasks (memoised; no tree DP),
     equals the listed polynomial;
  3. the sequence is NOT log-concave but IS unimodal;
  4. all listed trees are pairwise non-isomorphic (AHU canonical form rooted at the center(s)).
Usage: python3 cert993.py n file
"""
import sys
from functools import lru_cache

def parse(line):
    a, b = line.split('|')
    par = list(map(int, a.split()[2:]))
    poly = list(map(int, b.split()[1:]))
    return par, poly

def indep_poly(n, adj):
    nb = [0] * n
    for v in range(n):
        for w in adj[v]:
            nb[v] |= 1 << w
    @lru_cache(maxsize=None)
    def I(mask):
        if mask == 0:
            return (1,)
        # pick the vertex of maximum degree inside mask
        best, bd = -1, -1
        m = mask
        while m:
            v = (m & -m).bit_length() - 1
            m &= m - 1
            d = bin(nb[v] & mask).count('1')
            if d > bd:
                best, bd = v, d
        v = best
        if bd == 0:  # mask is an independent set: (1+x)^k
            k = bin(mask).count('1')
            from math import comb
            return tuple(comb(k, i) for i in range(k + 1))
        A = I(mask & ~(1 << v))
        B = I(mask & ~(1 << v) & ~nb[v])
        L = max(len(A), len(B) + 1)
        return tuple((A[i] if i < len(A) else 0) + (B[i - 1] if 1 <= i <= len(B) else 0) for i in range(L))
    r = I((1 << n) - 1)
    I.cache_clear()
    return list(r)

def centers(n, adj):
    deg = [len(adj[v]) for v in range(n)]
    leaves = [v for v in range(n) if deg[v] <= 1]
    rem = n
    while rem > 2:
        nl = []
        for v in leaves:
            rem -= 1
            for w in adj[v]:
                deg[w] -= 1
                if deg[w] == 1:
                    nl.append(w)
            deg[v] = 0
        leaves = nl
    return leaves

def ahu(v, p, adj):
    return '(' + ''.join(sorted(ahu(w, v, adj) for w in adj[v] if w != p)) + ')'

def canon(n, adj):
    sys.setrecursionlimit(10000)
    return min(ahu(c, -1, adj) for c in centers(n, adj))

def main():
    n = int(sys.argv[1])
    lines = [l for l in open(sys.argv[2]) if l.strip()]
    seen = set(); bad = 0
    for li, line in enumerate(lines):
        par, poly = parse(line)
        ok = len(par) == n and par[0] == -1 and sum(1 for p in par if p == -1) == 1
        adj = [[] for _ in range(n)]
        for v, p in enumerate(par):
            if p >= 0:
                adj[v].append(p); adj[p].append(v)
        # connectivity
        st, vis = [0], {0}
        while st:
            v = st.pop()
            for w in adj[v]:
                if w not in vis:
                    vis.add(w); st.append(w)
        ok = ok and len(vis) == n and sum(len(a) for a in adj) == 2 * (n - 1)
        P = indep_poly(n, adj)
        ok = ok and P == poly
        d = len(P) - 1
        lc = all(P[k] * P[k] >= P[k - 1] * P[k + 1] for k in range(1, d))
        dec = False; uni = True
        for k in range(1, d + 1):
            if P[k] < P[k - 1]: dec = True
            elif P[k] > P[k - 1] and dec: uni = False
        ok = ok and (not lc) and uni
        c = canon(n, adj)
        ok = ok and c not in seen
        seen.add(c)
        fails = [k for k in range(1, d) if P[k] * P[k] < P[k - 1] * P[k + 1]]
        print(f"tree {li+1}: ok={ok} alpha={d} LC fails at k={fails}")
        if not ok: bad += 1
    print(f"n={n}: {len(lines)} trees, {len(seen)} non-isomorphic, failures={bad}")

if __name__ == '__main__':
    main()
