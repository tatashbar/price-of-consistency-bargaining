"""Exact check of Lemmas 3(d) and 6 and Theorems 1-3 on random rational polygons.

Run:  python3 -I random_check.py   (from any folder; assertions must be enabled)
Writes results/random_check.out.  The random generator has a fixed seed; all
geometry and all comparisons are in rational arithmetic.

Each outer problem S has up to six efficient edges with random rational slopes
and lengths.  For each rule, the inner problems T are cuts of S that keep the
chosen point: caps at its height or its first coordinate (the cuts used by all
extremal examples of the paper), caps at random levels above it, half-planes
through it and further away, and combinations of two cuts.
"""
import random
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bargaining import Problem, Report, change, G, H, check_lemmas  # noqa: E402

out = Report("random_check")
rng = random.Random(20261216)
NPROB = 1000
FIFTH = Q(1, 5)


def rq(lo, hi, den=97):
    return Q(lo) + (Q(hi) - Q(lo)) * Q(rng.randint(1, den - 1), den)


def random_problem():
    while True:
        e = rng.randint(0, 6)
        slopes = sorted({rq(0, 1) ** 2 * 40 for _ in range(e)})
        y = rq(0, 1) if rng.random() < 0.4 else Q(0)
        x = rq(0, 3)
        pts = [(x, y)]
        for m in reversed(slopes):
            x, y = x - rq(0, 1), y + m * rq(0, 1)
            pts.append((x, y))
        shift = min(p[0] for p in pts)
        pts = [(p[0] - shift + rq(0, 1) * (rng.random() < 0.5), p[1]) for p in pts]
        pts = [(p[0], p[1]) for p in pts]
        try:
            S = Problem.hull(pts + [(0, max(p[1] for p in pts))])
        except AssertionError:
            continue
        if S.A > 0 and S.B > 0:
            return S


def cuts(S, p):
    yield S.cut(0, 1, p[1])
    yield S.cut(1, 0, p[0])
    yield S.cut(0, 1, p[1] + (S.B - p[1]) * rq(0, 1))
    yield S.cut(1, 0, p[0] + (S.A - p[0]) * rq(0, 1))
    for _ in range(3):
        a, b = rq(0, 1), rq(0, 1)
        yield S.cut(a, b, a * p[0] + b * p[1])
        yield S.cut(a, b, (a * p[0] + b * p[1]) * (1 + rq(0, 1) / 4))
    yield S.cut(0, 1, p[1]).cut(1, 0, p[0] + (S.A - p[0]) * rq(0, 1))
    a, b = rq(0, 1), rq(0, 1)
    yield S.cut(a, b, a * p[0] + b * p[1]).cut(0, 1, p[1] + (S.B - p[1]) * rq(0, 1))


stats = Counter()
worst = Counter()
caps = [Q(0), Q(1, 10), FIFTH, Q(1, 3), Q(9, 20)]
for n in range(NPROB):
    S = random_problem()
    fr = rq(0, Q(1, 2))
    for f in caps + [fr]:
        p = S.band_max(f)
        assert min(S.shares(p)) >= Q(1, 2)                     # Lemma 3(d)
        for T in cuts(S, p):
            if not (T.inside(S) and T.has(p)):
                continue
            stats["R_f pairs"] += 1
            q = T.band_max(f)
            if p == q:
                continue
            stats["R_f changed"] += 1
            check_lemmas(S, T, p, q)
            D1 = change(S, T, p, q, 1)
            assert 3 * D1 <= 1 - 2 * f, (S.P, T.P, f)              # Theorem 1
            if 1 - 2 * f > 0:
                worst["Theorem 1: largest D_1(R_f)/((1-2f)/3)"] = max(
                    worst["Theorem 1: largest D_1(R_f)/((1-2f)/3)"], 3 * D1 / (1 - 2 * f))
            if f == 0:                                              # Theorem 2
                t = p[0] / S.A
                for lam in (Q(0), Q(1, 4), Q(1, 2), Q(1)):
                    for i, (Bs, Bt) in enumerate([(S.A, T.A), (S.B, T.B)]):
                        den = (1 - lam) * Bs + lam * Bt
                        if q[i] > p[i]:
                            assert (q[i] - p[i]) / den <= G(p[i] / Bt)
                        else:
                            assert (p[i] - q[i]) / den <= H(t, 0, lam)
    p = S.capped()
    for T in cuts(S, p):
        if not (T.inside(S) and T.has(p)):
            continue
        stats["M pairs"] += 1
        q = T.capped()
        if p == q:
            continue
        stats["M changed"] += 1
        check_lemmas(S, T, p, q)
        for i, (Bs, Bt) in enumerate([(S.A, T.A), (S.B, T.B)]):
            d = abs(p[i] - q[i])
            assert d <= min(Q(7, 50) * Bs, FIFTH * Bt), (S.P, T.P)  # Theorem 3
        worst["Theorem 3: largest D_0(M)/0.14"] = max(
            worst["Theorem 3: largest D_0(M)/0.14"], change(S, T, p, q, 0) / Q(7, 50))
        worst["Theorem 3: largest D_1(M)/0.20"] = max(
            worst["Theorem 3: largest D_1(M)/0.20"], change(S, T, p, q, 1) / FIFTH)

out("random outer problems:", NPROB, "(seed 20261216)")
for k, v in stats.items():
    out(f"{k}: {v}")
for k, v in sorted(worst.items()):
    out(f"{k}: {float(v):.6f}" + (" (equal to 1 exactly)" if v == 1 else ""))
out("all random checks passed (Lemmas 3(d) and 6, Theorems 1-3)")
out.save()
