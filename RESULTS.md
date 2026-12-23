# Run log (23 December 2026, nice -n 10, shared 1.5 CPU)

Pilot / controls (spin annealing, code/spin.c):
- Q8: best 682 at t=1.9s of a 20s run (known optimum ex(Q8,C4)=682).
- Q9: best 1532 at t=23s of a 30s run (known odd-square optimum g(9)=1532, Wang).
- Q10: best 3324 (45s and 90s runs; exact odd-square optimum g(10)=3328 not reached).
- Q11: best 7231 (45s, seed 1).
- Q12: best 15634 (40s, seed 1) — below Kawane's 15680, not claimed.
- Q13: best 33525 (40s, seed 1).
- Q14: best 71762 (60s, seed 1) — below Kawane's 72192, not claimed.

Parallel tempering (code/pt.c, 16 replicas, T=0.08..1.8, init from SA best):
- Q10: 60s, no improvement over 3324.
- Q11: 90s, 7231 -> 7234 (seed 12). Continuation 80s, 20 replicas: no improvement.
- Q12: 90s, 15634 -> 15636 (still below Kawane, not claimed).
- Q13: 100s, 33525 -> 33539 (seed 14).

Edge-flip hybrid (code/hybrid.c, penalty A=2.5 per full square,
init from spin optimum, 50-60s each): Q9, Q10, Q11 no improvement.
So the claimed sets are odd-square; no non-odd improvement found.

Stop condition (set after pilot): stop when a PT continuation and a
hybrid run both fail to improve Q11, and one PT run has been done for
Q13. That condition was met; search stopped with Q11=7234, Q13=33539.

Verification (verify.py, two methods; adversarial.py):
- Q11: 7234 edges, 28160 squares, hist {1:6070, 3:22090}, C4=0,
  maximal, 0 feasible 1-1 swaps, spin-flip deltas in [-7,-1].
- Q13: 33539 edges, 159744 squares, hist {1:38382, 3:121362}, C4=0,
  maximal, 0 feasible 1-1 swaps, spin-flip deltas in [-7,-1].
- Mutation controls: adding a square-closing edge, duplicating an
  edge, and adding a non-hypercube pair are all rejected (3/3 each).

Note on a caught bug: an early spin.c version used parity without
mod 2 in J, giving spurious scores (939 in Q8); caught by the
independent square-histogram check, fixed, and all reported runs use
the corrected code. This is why certificates are checked from the
edge lists, not from search scores.
