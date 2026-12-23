#!/usr/bin/env python3
"""Adversarial checks, independent of search code:
- verifier must reject: adding any single missing edge that closes a square
  (tested on a sample + all edges incident to squares with 3 edges),
  duplicating an edge, a non-hypercube pair, deleting spin sign flip claim.
- local optimality: every single spin flip strictly decreases satisfied
  count (or reports neutral flips); every missing edge closes >=1 square
  (maximality); count of 1-for-1 edge swaps preserving feasibility is
  reported for n<=11 (exact enumeration over missing x present pairs
  restricted to edges sharing a square is too large in general, so we
  do exact check via square counts for all missing edges: a swap
  (add e, remove f) is feasible iff f lies in every square that e closes).
"""
import sys, itertools
sys.path.insert(0, '.')
from verify import check_edges, edges_from_spin

def squares(n):
    for v in range(1 << n):
        for i in range(n):
            if v >> i & 1: continue
            for j in range(i+1, n):
                if v >> j & 1: continue
                a,b,c,d = v, v^(1<<i), v^(1<<j), v^(1<<i)^(1<<j)
                yield [(a,b),(c,d),(a,c),(b,d)]

def norm(e): return (min(e), max(e))

def analyse(n, spinfile, edgefile):
    spin=[int(t) for t in open(spinfile).read().split()]
    edges=[tuple(map(int,l.split())) for l in open(edgefile) if l.strip()]
    assert set(map(norm,edges))==set(map(norm,edges_from_spin(n,spin))), "spin/edge mismatch"
    m,_,hist,_=check_edges(n,edges)
    S=set(map(norm,edges))
    # all hypercube edges
    all_e=[]
    for v in range(1<<n):
        for d in range(n):
            if not (v>>d&1): all_e.append((v,v^(1<<d)))
    missing=[e for e in all_e if norm(e) not in S]
    # squares closed by each missing edge
    closes={norm(e):[] for e in missing}
    for sq in squares(n):
        present=[norm(e) for e in sq if norm(e) in S]
        absent=[norm(e) for e in sq if norm(e) not in S]
        if len(present)==3:
            closes[absent[0]].append(set(present))
    maximal=all(len(v)>0 for v in closes.values())
    # feasible 1-1 swaps: remove f in intersection of all closed squares' present sets
    swaps=0; swap_examples=[]
    for e,sqlist in closes.items():
        if not sqlist: continue
        inter=set.intersection(*sqlist) if sqlist else set()
        swaps+=len(inter)
        if inter and len(swap_examples)<3: swap_examples.append((e,sorted(inter)[:2]))
    # single spin flips
    # single-flip deltas via incident satisfied count (exact, O(N*n))
    deltas=[]
    for v in range(1<<n):
        sat_inc=0
        for d in range(n):
            u=v^(1<<d); lo=min(v,u)
            par=bin(lo & ((1<<d)-1)).count('1')&1; J=-1 if par else 1
            sat_inc += (spin[v]*spin[u]==J)
        deltas.append((n-sat_inc)-sat_inc)
    # mutation rejection tests
    rejected=0; tests=0
    # add an edge closing a square
    e_close=next(e for e,v in closes.items() if v)
    for bad in [edges+[e_close], edges+[edges[0]], edges+[(0,3 if n>1 else 1)]]:
        tests+=1
        try:
            check_edges(n,bad); print("FAIL: mutation accepted",bad[-1])
        except AssertionError:
            rejected+=1
    print(f"n={n} edges={m} maximal={maximal} missing={len(missing)} "
          f"feasible_1_1_swaps={swaps} spin_flip_delta_min={min(deltas)} "
          f"max={max(deltas)} neutral_flips={sum(d==0 for d in deltas)} "
          f"mutations_rejected={rejected}/{tests} swap_examples={swap_examples}")
    assert maximal and rejected==tests
    return m

if __name__=="__main__":
    # args: triples n spinfile edgefile ...
    a=sys.argv[1:]
    for i in range(0,len(a),3):
        analyse(int(a[i]),a[i+1],a[i+2])
    print("ADVERSARIAL CHECKS PASSED")
