# Programs for "The Price of Consistency in Two-Player Bargaining"

Python 3.11.0, standard library only. Each program runs from any folder in isolated mode
(`python3 -I code/<name>.py`, or the full path to the program) and writes its printed output to `results/`.
Assertions must be enabled (do not use `python -O`): the programs stop if a checked statement fails. No data are
read; the random generator of `random_check.py` has a fixed seed, so every run gives the same output. Run times
are wall times of one run on a desktop computer.

Sections, theorems, propositions and lemmas are those of the paper (they are numbered separately).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `bargaining.py` | - | - | module imported by the other programs: problems as polygons with rational vertices, intersection with half-planes, the Nash point, the Kalai-Smorodinsky point, the rules R_f and M, the change measure D_lambda, the grid of problems, and the checks of Lemma 6 (chord inequalities) |
| `grid_check.py` | 7 min | `results/grid_check.out` | exact check on all 1,107 problems with efficient vertices in {0,...,6}^2 and all 354,928 nested pairs: Lemmas 3(d), 5 and 8 on every problem, Lemma 6 on every changed pair, Theorem 1 at eleven caps, D_lambda <= D_1 at eleven weights, the gain and loss bounds of Theorem 2, the four inequalities of Theorem 3 for M; grid maxima of D_lambda(R_f) and D_lambda(M); and every example of the paper (Theorem 1 lower bound, Theorem 2 gain example, 6,050 inequalities for the bound H, 1,925 for the bound J, Proposition 2, sharpness in Theorem 3, Theorem 4, Proposition 3) |
| `random_check.py` | 5 min | `results/random_check.out` | the same checks (Lemma 3(d) for R_f, Lemma 6, Theorems 1, 2 and 3) on 1,000 random rational outer problems with up to six efficient edges, each cut in twelve ways that keep the chosen point, for six caps and for M; largest ratios of the computed changes to the bounds |
| `constants.py` | 10 s | `results/constants.out` | the root t* and the constant C of Theorem 2, the weight lambda* where the two terms of Theorem 2 are equal, (3 - sqrt 7)/2 and (1 - 3C)/2 of Proposition 2, Table 1 (V(0,lambda) and D_lambda(M)), Table 2 (bounds of Proposition 1), the cap 0.0432 where the two lower bounds of Proposition 1 cross at lambda = 0, and the interval of Proposition 3 |

## Notes

- `grid_check.py` and `random_check.py` use only rational arithmetic (`fractions.Fraction`): no floating point
  and no tolerance enters any check. They check finite families of polygons; the proofs are in the paper.
- `constants.py` uses 50-digit decimal arithmetic. The roots are found by bisection on intervals where the paper
  proves a sign change and monotonicity; the maxima over t and m in Table 2 are found on a grid of step 1/2000
  refined by golden-section search, and are computed values rounded to four decimals.
- Changing the grid size N in `grid_check.py` changes the counts and can increase the run time considerably.
