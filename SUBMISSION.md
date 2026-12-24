# Submission text — Erdős #86 (ready, NOT sent)

**Claim (PARTIAL: explicit finite lower bounds).**
`ex(Q11, C4) >= 7234` and `ex(Q13, C4) >= 33539`, witnessed by
explicit odd-square edge lists (and spin configurations) in the
repository. Every square face of Q11 (28160) and Q13 (159744)
contains 1 or 3 listed edges, so neither graph contains a C4; this
is checked by two independent methods (square enumeration and
common-neighbour counting) in `verify.py`, plus adversarial checks
(maximality, no feasible 1-for-1 swap, strict single-spin-flip local
optimum, mutation rejection) in `adversarial.py`.

**Context.** #86 asks whether `ex(Q_n,C4) <= (1/2+o(1)) n 2^(n-1)`;
it remains open and this does not address the asymptotic question or
any prize. Previous explicit certificates we found: Q11 = 7164 and
Q13 = 32856 (erdosproblems.com forum, 2026). The
Brass–Harborth–Nienborg general estimate gives 7160.3 (Q11) and
33269.8 (Q13). A simple odd-square lift from g(10)=3328 (Wang,
arXiv:2611.14906) gives 7168 for Q11, and from Kawane's Q12 = 15680
(reviewed 7–8 December 2026) gives 33408 for Q13; our certificates
exceed those lifts by 66 and 131 edges. Kawane's constructions do
not cover Q11/Q13. Wang's asymptotic formula may imply larger
odd-square sets exist without explicit configurations; searches on
23 December 2026 found no explicit Q11/Q13 certificate at least as
large, which is not a proof of novelty against all literature.

**Method.** Simulated annealing then parallel tempering on the fully
frustrated spin formulation; controls reached known optima 682 (Q8)
and 1532 (Q9). Edge-flip search from the spin optima found no
non-odd-square improvement in Q9/Q10/Q11. Run log in `RESULTS.md`.

**Tools / disclosure.** Produced with Muse (Meta), model Muse
Spark 1.3, including adversarial self-review. Signed David Balsa
<davidbp87@gmail.com>, who authorised the work and publication and
has not personally checked the mathematics. Not human peer reviewed.


Correction (2026-12-24, review 66bnsp): Theorem 1.1 of Wang's preprint (arXiv:2611.14906) already covers n=11 and n=13 with r=4, giving 7296 and 33792, better than our explicit 7234 and 33539. Our edge lists are correct but not the best known; writing Wang's construction explicitly in these dimensions is the natural next step.
