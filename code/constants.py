"""Constants and tables of the paper: C, V(0, lambda), the bounds for 0 < f < 1/2.

Run:  python3 -I constants.py   (from any folder)
Writes results/constants.out.  Decimal arithmetic with 50 digits.  Roots are
found by bisection on intervals where the paper proves a sign change and
monotonicity; maxima over t and m in the bounds table are found on a grid of
step 1/2000 refined by golden-section search (computed values, rounded to four
decimals).
"""
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bargaining import Report  # noqa: E402

getcontext().prec = 50
out = Report("constants")
ONE, HALF = D(1), D("0.5")


def bisect(fn, a, b, steps=200):
    """Root of fn on [a, b], fn(a) <= 0 <= fn(b)."""
    assert fn(a) <= 0 <= fn(b)
    for _ in range(steps):
        m = (a + b) / 2
        if fn(m) < 0:
            a = m
        else:
            b = m
    return (a + b) / 2


def G(t):
    return t * t * (1 - t) / (1 - t + t * t)


def H(t, f, lam):
    return t * (1 - t - f) / ((2 - t) * (1 - lam + lam * t))


def J(m, f):
    al = (1 + f) / (1 + m)
    be = 1 - m * al
    return (1 - f * be) / (m + be) - al


def gridmax(fn, a, b, n=2000):
    """Maximum of fn on [a, b]: grid search, then golden-section refinement."""
    xs = [a + (b - a) * i / n for i in range(n + 1)]
    k = max(range(n + 1), key=lambda i: fn(xs[i]))
    lo, hi = xs[max(k - 1, 0)], xs[min(k + 1, n)]
    r = (D(5).sqrt() - 1) / 2
    for _ in range(120):
        c, d = hi - r * (hi - lo), lo + r * (hi - lo)
        if fn(c) >= fn(d):
            hi = d
        else:
            lo = c
    return max(fn(xs[k]), fn((lo + hi) / 2))


def hmax0(lam):
    """max over [1/2, 1] of H(t, 0, lam): the derivative numerator is decreasing."""
    def num(t):
        return (1 - 2 * lam) * t * t + (4 * lam - 4) * t + 2 - 2 * lam
    if num(HALF) <= 0:
        return HALF, H(HALF, 0, lam)
    t = bisect(lambda s: -num(s), HALF, ONE)
    return t, H(t, 0, lam)


t0 = bisect(lambda z: z ** 3 - 2 * z ** 2 + 4 * z - 2, HALF, ONE)
C = G(t0)
out(f"root of t^3-2t^2+4t-2 in [1/2,1]: t* = {t0:.12f}")
out(f"C = G(t*) = {C:.12f}")
lam_star = bisect(lambda l: hmax0(l)[1] - C, D(0), ONE)
out(f"max_t H(t,0,lambda) = C at lambda* = {lam_star:.9f}")
out(f"(3 - sqrt 7)/2 = {(3 - D(7).sqrt()) / 2:.9f}")
out(f"(1 - 3C)/2 = {(1 - 3 * C) / 2:.9f}  (cap below which (1-2f)/3 > C)")
out("")
out("Theorem 2: V(0,lambda) = max{C, max_t H(t,0,lambda)}")
out("lambda  argmax_t H   max_t H      V(0,lambda)  D_lambda(M)")
for s in ["0", "0.1", "0.2", "0.25", "0.3", "0.4", "0.5", "0.6", "0.7", "0.75", "0.8", "0.9", "1"]:
    lam = D(s)
    t, h = hmax0(lam)
    out(f"{lam:<6}  {t:.6f}     {h:.8f}   {max(C, h):.8f}   {D('0.14') / (1 - D('0.3') * lam):.8f}")
out("")
out("Proposition 1 (Section 7): lower bound max{max_t H, max_m J}; upper bound min{(1-2f)/3, V(0,lambda)}, and also")
out("D_lambda(M) = 0.14/(1-0.3 lambda) when f >= 1/5")
out("f      lambda  max_t H  max_m J  lower    upper")
for f in [D('0.02')] + [D(i) / 20 for i in range(1, 10)]:
    K = (1 - 2 * f) / 3
    jm = gridmax(lambda m: J(m, f), max(f, D('0.0001')), ONE)
    for s in ["0", "0.5", "1"]:
        lam = D(s)
        hm = gridmax(lambda t: H(t, f, lam), HALF, ONE)
        up = min(K, max(C, hmax0(lam)[1]))
        if f >= D('0.2'):
            up = min(up, D('0.14') / (1 - D('0.3') * lam))
        out(f"{f:<5}  {s:<6}  {hm:.4f}   {jm:.4f}   {max(hm, jm):.4f}   {up:.4f}")
fJ = bisect(lambda f: gridmax(lambda t: H(t, f, D(0)), HALF, ONE) - gridmax(lambda m: J(m, f), f, ONE),
           D(0), D("0.05"), steps=40)
out(f"at lambda = 0, max_m J - max_t H changes sign in [0, 0.05] at f = {fJ:.4f}; max_m J(m,0) = {gridmax(lambda m: J(m, D(0)), D(0), ONE):.6f}")
out("")
out(f"Proposition 3 interval: [4/35, 7/50] = [{D(4) / 35:.9f}, {D(7) / 50:.9f}]")
out.save()
