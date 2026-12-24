# Erdős Problem #86 — explicit C4-free subgraphs of Q11 and Q13

**Result (finite partial result, not a solution of #86).**
Explicit odd-square (hence C4-free) subgraphs with

- **7234 edges in Q11**, so `ex(Q11, C4) >= 7234`;
- **33539 edges in Q13**, so `ex(Q13, C4) >= 33539`.

Certificates are in `certificates/` as edge lists and as spin
configurations. Both are verified by two independent methods in
`verify.py` (square-face enumeration and common-neighbour counting),
and pass the adversarial checks in `adversarial.py` (inclusion-maximal,
no feasible 1-for-1 edge swap, strict single-spin-flip local optimum,
mutation rejection).

## The problem

Erdős Problem #86 (open; $100 prize as listed on erdosproblems.com)
asks whether every subgraph of the n-dimensional hypercube Q_n with
at least (1/2 + o(1)) * n * 2^(n-1) edges contains a 4-cycle, i.e.
whether `f(n) = ex(Q_n, C4)` satisfies `f(n) <= (1/2+o(1)) n 2^(n-1)`.
This is an asymptotic question and is **not** resolved here. The best
upper density bound we are aware of is < 0.59088405 (Zhou, Ma, Yang,
Ren, Yang and Li, arXiv:2611.27284v3, 15 December 2026, unrefereed),
which also proves `ex(Q7,C4) = 304` and `ex(Q8,C4) = 682`. No prize
eligibility is claimed: a finite lower bound does not settle #86.

## Odd-square construction

Fix the fully frustrated signing `J(x, x+e_d) = (-1)^(sum_{mu<d} x_mu)`.
Every square face has J-product -1. For a spin configuration
`s : V -> {+1,-1}`, call an edge *satisfied* if `s(u)s(v) = J(u,v)`.
Every square then contains an odd number (1 or 3) of satisfied edges,
so the satisfied edge set is C4-free (every 4-cycle of Q_n is a square
face), and so is its complement. Maximising satisfied edges is the
fully frustrated Ising ground-state problem; its optimum is the
odd-square maximum `g(n) <= f(n)`. Wang (arXiv:2611.14906, November
2026) determined `g(n)` in several dimensions, including
`g(9) = 1532` and `g(10) = 3328` (the latter from
`F_{r^2+1} = (r^2-r+1)2^(r^2-1)` at r = 3), and an asymptotic formula
`g(n) = (n + sqrt(n) - O(n^(-1/2))) 2^(n-2)`.

## Context and novelty (with caveats)

| n | this work | previous explicit certificate found | BHN estimate | simple lift bound |
|---|-----------|--------------------------------------|--------------|-------------------|
| 11 | **7234** | 7164 (erdosproblems.com forum, 2026) | 7160.3 | 7168 |
| 13 | **33539** | 32856 (erdosproblems.com forum, 2026) | 33269.8 | 33408 |

- "BHN estimate" is `(1/2)(n + 0.9 sqrt(n)) 2^(n-1)`, the general
  Brass–Harborth–Nienborg (1995) lower-bound estimate for n >= 9 as
  quoted in the forum post.
- "Simple lift bound": from an odd-square set in Q_m with spin s, the
  extension `s(x,0)=s(x), s(x,1)=-s(x)` gives an odd-square set in
  Q_{m+1} with `2*g(m) + 2^(m-1)` edges (exactly half the matching
  edges are satisfied). Applied to `g(10)=3328` this gives 7168 for
  Q11; applied to Kawane's Q12 construction with 15680 edges
  (erdosproblemaday submission, reviewed 7–8 December 2026) it gives
  33408 for Q13. Our certificates exceed both lifts, by 66 and 131
  edges respectively.
- Kawane's December 2026 constructions cover even dimensions
  12, 14, 18, 20, 22, 24 and 27–35, with Q12 = 15680 and Q14 = 72192
  verified explicitly; they do not cover Q11 or Q13. Wang's
  asymptotic formula may imply the existence of larger odd-square
  sets in these dimensions without giving explicit configurations or
  exact counts. Searches on 23 December 2026 found no explicit
  Q11/Q13 certificate with at least as many edges; that is not a
  proof that none exists in the literature. The claim is therefore:
  explicit certificates improving the explicit values and simple
  bounds above, not a claim of optimality or of the best lower bound
  implied by all theory.

## How they were found

Simulated annealing on spins (`code/spin.c`, single-spin flips,
restart-from-best with perturbation), then parallel tempering
(`code/pt.c`, 16 replicas) initialised from the annealing best.
All runs nice'd on a shared 1.5-CPU machine; see `RESULTS.md` for the
run log, controls and stop condition. Controls: the same annealing
reached the known optima 682 in Q8 (1.9 s) and 1532 in Q9 (23 s), and
3324 in Q10 (below the exact odd-square optimum 3328, as expected).
Edge-flip annealing (`code/hybrid.c`, penalty per full square)
starting from the spin optima found no improvement in Q9, Q10 or Q11,
so no non-odd-square improvement is claimed.

## Verification

```
python3 verify.py 11 certificates/q11_7234.edges
python3 verify.py --spin 11 certificates/q11_7234.spin
python3 verify.py 13 certificates/q13_33539.edges
python3 verify.py --spin 13 certificates/q13_33539.spin
python3 adversarial.py 11 certificates/q11_7234.spin certificates/q11_7234.edges \
                       13 certificates/q13_33539.spin certificates/q13_33539.edges
```

Expected: Q11 edges=7234, squares_checked=28160, square_hist
{1: 6070, 3: 22090}; Q13 edges=33539, squares_checked=159744,
square_hist {1: 38382, 3: 121362}; C4=0 by both methods;
adversarial: maximal=True, feasible_1_1_swaps=0,
spin_flip_delta_max=-1, mutations_rejected=3/3 for both.

SHA-256 hashes of all files are in `SHA256SUMS`.

## Authorship and AI disclosure

Signed: David Balsa <davidbp87@gmail.com>. Produced with Muse
(Meta), model Muse Spark 1.3, including adversarial self-review.
David authorised the work and publication; he has not personally
checked the mathematics. Not human peer reviewed.


Correction (2026-12-24, review 66bnsp): Theorem 1.1 of Wang's preprint (arXiv:2611.14906) already covers n=11 and n=13 with r=4, giving 7296 and 33792, better than our explicit 7234 and 33539. Our edge lists are correct but not the best known; writing Wang's construction explicitly in these dimensions is the natural next step.
