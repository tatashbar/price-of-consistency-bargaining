"""Exact check of Lemmas 3, 5, 6 and 8 and Theorems 1-3 on all grid polygons, and of the examples.

Run:  python3 -I grid_check.py   (from any folder; assertions must be enabled)
Writes results/grid_check.out.  Rational arithmetic throughout; no input data.
"""
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bargaining import Problem, Report, change, grid_problems, G, H, check_lemmas  # noqa: E402

out = Report("grid_check")
caps = [Q(i, 20) for i in range(11)]
lams = [Q(i, 10) for i in range(11)]
FIFTH, CAP = Q(1, 5), Q(43, 50)

L = grid_problems(6)
out("Part 1. Grid polygons with efficient vertices in {0,...,6}^2")
out("problems:", len(L))

# Lemma 3(d), Lemma 5 and Lemma 8 (properties of the rules) on every grid problem.
altered = 0
for S in L:
    N, K = S.nash(), S.ks()
    assert min(S.shares(N)) >= Q(1, 2) and min(S.shares(K)) >= Q(1, 2)
    for f in caps:
        p = S.band_max(f)
        assert min(S.shares(p)) >= Q(1, 2)
        assert p == N or S.gap(p) == f
        assert min(N[0], K[0]) <= p[0] <= max(N[0], K[0])
    m = S.capped()
    assert S.gap(m) <= FIFTH and min(S.shares(m)) >= Q(1, 2)
    assert max(S.shares(m)) <= CAP or m == K
    altered += m != S.band_max(FIFTH)

stats = Counter()
peak = {(f, l): Q(0) for f in caps for l in lams}
peakM = {0: Q(0), 1: Q(0)}
for S in L:
    for T in L:
        if T is S or not T.inside(S):
            continue
        stats["nested pairs"] += 1
        both = T.A < S.A and T.B < S.B
        for f in caps:
            p = S.band_max(f)
            if not T.has(p):
                continue
            stats["R_f: eligible (pair, cap)"] += 1
            q = T.band_max(f)
            if p == q:
                continue
            stats["R_f: changed"] += 1
            stats["R_f: changed, both ideals smaller"] += both
            check_lemmas(S, T, p, q)
            D1 = change(S, T, p, q, 1)
            assert 3 * D1 <= 1 - 2 * f                       # Theorem 1
            for l in lams:
                D = change(S, T, p, q, l)
                assert D <= D1
                peak[f, l] = max(peak[f, l], D)
            if f == 0:                                       # Theorem 2
                t = p[0] / S.A
                for i, (Bs, Bt) in enumerate([(S.A, T.A), (S.B, T.B)]):
                    for l in lams:
                        den = (1 - l) * Bs + l * Bt
                        if q[i] > p[i]:
                            assert (q[i] - p[i]) / den <= G(p[i] / Bt)
                        else:
                            assert (p[i] - q[i]) / den <= H(t, 0, l)
        p = S.capped()
        if T.has(p):
            stats["M: eligible"] += 1
            q = T.capped()
            if p != q:
                stats["M: changed"] += 1
                check_lemmas(S, T, p, q)
                for i, (Bs, Bt) in enumerate([(S.A, T.A), (S.B, T.B)]):
                    assert abs(p[i] - q[i]) <= min(Q(7, 50) * Bs, FIFTH * Bt)  # Theorem 3
                for l in peakM:
                    peakM[l] = max(peakM[l], change(S, T, p, q, l))
for k, v in stats.items():
    out(f"{k}: {v}")
out("M differs from R_1/5 on", altered, "problems")
out("largest D_lambda(R_f) on the grid, by cap f, at lambda = 0, 1/2, 1:")
for f in caps:
    assert peak[f, 1] == (1 - 2 * f) / 3
    out(" ", f, peak[f, 0], peak[f, Q(1, 2)], peak[f, 1])
out("largest D_0(M) =", peakM[0], " largest D_1(M) =", peakM[1])
out("all grid checks passed (Lemmas 3, 5, 6 and 8, Theorem 1 at 11 caps, Theorem 2 at 11 weights, Theorem 3)")

out("")
out("Part 2. Examples of the paper")
# Theorem 1, lower bound: triangle capped at height 1/2.
tri = Problem([(0, 1), (1, 0)])
half = tri.cut(0, 1, Q(1, 2))
for f in caps:
    p, q = tri.band_max(f), half.band_max(f)
    assert p == (Q(1, 2), Q(1, 2)) and half.has(p)
    assert change(tri, half, p, q, 1) == (1 - 2 * f) / 3
    assert q == ((2 - f) / 3, (1 + f) / 3) or f == Q(1, 2)
out("Theorem 1 example: D_1 = (1-2f)/3 on the capped triangle at all 11 caps")

# Theorem 2, gain example.
for t in [Q(1, 2), Q(3, 5), Q(16, 25), Q(7, 10), Q(9, 10), Q(99, 100)]:
    c = t / (1 - t + t * t)
    S = Problem.hull([(0, 1), (c, t * c), (1, 0)])
    T = S.cut(0, 1, t)
    assert S.ks() == (t, t) and T.has((t, t)) and T.ks() == (c, t * c)
    assert c - t == G(t)
    for l in lams:
        assert change(S, T, S.ks(), T.ks(), l) >= G(t)
out("Theorem 2 gain example: change G(t) for t in {1/2, 3/5, 16/25, 7/10, 9/10, 99/100}")

# Lower bound H: symmetric example, 50 heights x 11 caps x 11 weights.
count = 0
for i in range(50, 100):
    t = Q(i, 100)
    S = Problem.hull([(0, 1), (t, t), (1, 0)])
    T = S.cut(0, 1, t)
    for f in caps:
        assert S.band_max(f) == (t, t)
        q = T.band_max(f)
        for l in lams:
            assert change(S, T, (t, t), q, l) >= H(t, f, l)
            count += 1
out(f"Lower bound H: {count} inequalities on the symmetric example")

# Lower bound J: tilted square, capped at the chosen height.
count = 0
for mi in range(1, 21):
    m = Q(mi, 20)
    S = Problem([(0, 1), (1, 1 - m)])
    for f in caps:
        if f > m:
            continue
        al = (1 + f) / (1 + m)
        be = 1 - m * al
        J = (1 - f * be) / (m + be) - al
        p = S.band_max(f)
        T = S.cut(0, 1, p[1])
        for l in lams:
            assert change(S, T, p, T.band_max(f), l) >= J
            count += 1
out(f"Lower bound J: {count} inequalities on the tilted squares (rule R_f)")

# Proposition 2: P = [0,1]^2 with y <= 1 - x/2, capped at the height of R_f.
P = Problem([(0, 1), (1, Q(1, 2))])
n = 0
for f in caps:
    a, b = P.band_max(f)
    assert (a, b) == (2 * (1 + f) / 3, (2 - f) / 3)
    U = P.cut(0, 1, b)
    keeps = U.band_max(f) == (1, Q(1, 2))
    assert keeps == (2 * f * f - 6 * f + 1 <= 0)
    if keeps:
        n += 1
        for l in lams:
            assert change(P, U, (a, b), (1, Q(1, 2)), l) == (1 - 2 * f) / 3
out(f"Proposition 2: R_f keeps Nash on the capped problem exactly for 2f^2-6f+1 <= 0 "
    f"({n} of the 11 caps), and then D_lambda = (1-2f)/3 at all 11 weights")

# Theorem 3, sharpness.
S = Problem.hull([(0, 1), (Q(1, 2), Q(7, 10)), (1, 0)])
T = S.cut(0, 1, Q(7, 10))
assert S.nash() == (Q(1, 2), Q(7, 10)) and S.capped() == (Q(1, 2), Q(7, 10))
assert T.capped() == (Q(3, 5), Q(14, 25)) and T.shares(T.capped()) == (Q(3, 5), Q(4, 5))
for l in lams:
    assert change(S, T, S.capped(), T.capped(), l) == Q(7, 50) / (1 - Q(3, 10) * l)
out("Theorem 3 sharpness: change 0.14/(1-0.3 lambda) at all 11 weights")

# Theorem 4 and Proposition 3.
Qt = Problem([(0, 1), (2, 0)])
assert Qt.band_max(FIFTH) == (1, Q(1, 2)) and Qt.capped() == (1, Q(1, 2))
assert P.inside(Qt) and P.has((1, Q(1, 2)))
assert P.band_max(FIFTH) == (Q(4, 5), Q(3, 5)) == P.capped()
U = P.cut(0, 1, Q(3, 5))
assert U.nash() == (1, Q(1, 2)) and U.shares(U.nash()) == (1, Q(5, 6))
assert change(P, U, (Q(4, 5), Q(3, 5)), U.nash(), 0) == Q(1, 5)
assert U.capped() == (Q(10, 11), Q(6, 11))
out("Theorem 4: on U, Nash has shares (1, 5/6); keeping it gives D_0 >= 1/5; "
    f"M chooses ({U.capped()[0]}, {U.capped()[1]}) with D_0 change",
    change(P, U, P.capped(), U.capped(), 0))
W = P.cut(1, 0, Q(4, 5))
z = Q(4, 35)
qz = (Q(4, 5) - z, Q(3, 5) + z / 2)
assert W.has(qz) and W.gap(qz) == FIFTH and W.height(qz[0]) == qz[1]
assert W.band_max(FIFTH) == qz
for k in range(1, 100):              # efficient points of W with a smaller move break the cap
    zz = z * k / 100
    assert W.gap((Q(4, 5) - zz, Q(3, 5) + zz / 2)) > FIFTH
out("Proposition 3: on P cut at x = 4/5 every fair choice moves the first gain by at least", z,
    "and M moves by", Q(4, 5) - W.capped()[0])
out("all examples passed")
out.save()
