#!/usr/bin/env python3
"""Independent verifier: edge list is a C4-free subgraph of Q_n.
Two methods: (1) enumerate all square faces; (2) common-neighbour count
for every vertex pair (C4 iff some pair has >=2 common neighbours).
Usage: verify.py N_DIM FILE [FILE...]   (also checks spin files with --spin)
"""
import sys
from collections import Counter

def check_edges(n, edges):
    N = 1 << n
    seen = set()
    adj = [set() for _ in range(N)]
    for a, b in edges:
        assert 0 <= a < N and 0 <= b < N, f"vertex out of range {a} {b}"
        assert a != b
        x = a ^ b
        assert x & (x - 1) == 0, f"not a hypercube edge {a} {b}"
        key = (min(a, b), max(a, b))
        assert key not in seen, f"duplicate edge {key}"
        seen.add(key)
        adj[a].add(b); adj[b].add(a)
    # method 1: square faces
    hist = Counter(); full = 0; squares = 0
    for v in range(N):
        for i in range(n):
            if v >> i & 1: continue
            for j in range(i + 1, n):
                if v >> j & 1: continue
                squares += 1
                a, b, c, d = v, v ^ (1 << i), v ^ (1 << j), v ^ (1 << i) ^ (1 << j)
                k = sum((min(p, q), max(p, q)) in seen
                        for p, q in [(a, b), (c, d), (a, c), (b, d)])
                hist[k] += 1; full += (k == 4)
    assert squares == (n * (n - 1) // 2) * (1 << (n - 2))
    assert full == 0, f"{full} full squares (C4s)"
    # method 2: common neighbours
    maxcn = 0
    for a in range(N):
        cnt = Counter()
        for u in adj[a]:
            for w in adj[u]:
                if w > a:
                    cnt[w] += 1
        if cnt:
            maxcn = max(maxcn, max(cnt.values()))
    assert maxcn <= 1, f"pair with {maxcn} common neighbours => C4"
    degs = Counter(len(adj[v]) for v in range(N))
    return len(seen), squares, dict(sorted(hist.items())), dict(sorted(degs.items()))

def edges_from_spin(n, spin):
    assert len(spin) == (1 << n) and set(spin) <= {-1, 1}
    out = []
    for v in range(1 << n):
        for d in range(n):
            if v >> d & 1: continue
            u = v ^ (1 << d)
            par = bin(v & ((1 << d) - 1)).count("1") & 1
            J = -1 if par else 1
            if spin[v] * spin[u] == J:
                out.append((v, u))
    return out

def main():
    args = sys.argv[1:]
    spin_mode = "--spin" in args
    args = [a for a in args if a != "--spin"]
    n = int(args[0])
    for fn in args[1:]:
        if spin_mode:
            spin = [int(t) for t in open(fn).read().split()]
            edges = edges_from_spin(n, spin)
        else:
            edges = [tuple(map(int, line.split())) for line in open(fn) if line.strip()]
        m, sq, hist, degs = check_edges(n, edges)
        print(f"OK n={n} file={fn} edges={m} squares_checked={sq} "
              f"square_hist={hist} degree_hist={degs} C4=0")
    print("ALL VERIFIED")

if __name__ == "__main__":
    main()
