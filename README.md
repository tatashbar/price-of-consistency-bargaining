# The Price of Consistency in Two-Player Bargaining: Proportional Gains, Surviving Agreements and the Choice of Scale

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25264183 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25264184

## What this is

A paper (`paper/price_of_consistency_bargaining.pdf`, with its LaTeX source), the programs behind its exact
checks and its tables (`code/`), and their saved outputs (`results/`).

## Summary

How much must a two-player bargaining rule change its agreement when the feasible set shrinks but the agreement
remains feasible? Independence of irrelevant alternatives requires no change; the Nash solution meets it, but it
can give the two players very different fractions of their ideal gains. The paper caps the difference between
these fractions (the gap) at f and measures the largest change of the agreement, player by player, divided by a
weighted mean of the original and the restricted ideal gain, with weight lambda on the restricted ideal.
V(f,lambda) is the smallest possible worst change over all efficient, symmetric and scale-invariant rules whose
gap never exceeds f.

- **Restricted scale.** V(f,1) = (1-2f)/3 for 0 <= f <= 1/2, attained by the rule that maximizes the Nash
  product among agreements with gap at most f; V(f,lambda) = 0 for f >= 1/2, attained by the Nash solution.
- **Equal shares.** For f = 0 the only admissible rule is the Kalai-Smorodinsky solution; V(0,lambda) is given
  in closed form for every lambda and equals 0.19160... on the original scale.
- **Intermediate caps.** Lower bounds valid for every rule and upper bounds from explicit rules. The rule that
  maximizes the Nash product within the cap, which is optimal on the restricted scale, has the same worst change
  (1-2f)/3 on every scale when f >= (3 - sqrt 7)/2.
- **A second rule at f = 1/5.** A rule that also caps the larger fraction at 0.86 has worst change 0.14/(1-0.3
  lambda) for every lambda, and is optimal on the restricted scale.
- **Two scales.** At the cap 1/5, a rule that is optimal on the restricted scale and keeps every Nash agreement
  that meets the cap has worst change at least 1/5 on every scale, so it is optimal on no other scale; among
  rules optimal on the restricted scale, the best worst change on the original scale lies in [4/35, 7/50].

Limits. The exact value of V(f,lambda) for 0 < f < 1/2 and lambda < 1 is not determined; at f = 1/5 and lambda =
0 the bounds leave the interval [0.1000, 0.14]. Whether some rule is optimal on every scale at once is open; the
result on two scales is proved for the cap 1/5 only. The results depend on the chosen measures: the gap between
shares, the largest change over the two players, and the weighted mean of the ideal gains as the scale. The
exact checks cover finite families of polygons (a grid and a random sample), and the tables are computed values.
The closest earlier work is Rachmilevitch (2014), who compares the change of a solution under contraction with
that of the Kalai-Smorodinsky solution; midpoint domination of the Nash solution is due to Sobel (1981), as
reported by Rachmilevitch. The paper has a section on its limits, and its last section lists which statements
are proved, which are also checked by exact computation and which are only computed.

## How to run

Python 3.11.0, standard library only (`requirements.txt` lists no packages). From any folder:

    python3 -I code/grid_check.py
    python3 -I code/random_check.py
    python3 -I code/constants.py

(On Windows, `py -3 -I` in place of `python3 -I`; give the path to the program.) The first checks the lemmas and
Theorems 1-3 in exact rational arithmetic on all 1,107 grid polygons and on the examples of the paper and writes
`results/grid_check.out`; the second runs the same checks on random rational polygons and writes
`results/random_check.out`; the third computes the constants and tables and writes `results/constants.out`.
Together they take about twelve minutes. `code/README.md` gives the output files, the run times and the
statements of the paper that each program supports. To rebuild the paper: `pdflatex
price_of_consistency_bargaining.tex`, three times, in `paper/`; the figure is drawn in the source with TikZ, and
the reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of
that name in the paper. The author has read the statements of the results and followed the overall structure of
the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a
second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The
author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
