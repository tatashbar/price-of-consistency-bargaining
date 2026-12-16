"""Exact tools for two-player bargaining problems given by polygons.

A problem is a compact, convex, downward closed polygon S in the nonnegative
quadrant with positive ideal gains A = max x and B = max y.  It is stored by
its strongly efficient vertex chain (x_0, B), ..., (A, y_end): first
coordinates strictly increase, second coordinates strictly decrease and the
slopes strictly decrease.  S is the box [0, A] x [0, B] intersected with the
half-planes i*x + j*y <= k spanned by consecutive chain vertices.

All coordinates are Fractions, so every comparison below is exact.  The module
is imported by the programs in this folder; it prints nothing.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

RESULTS = Path(__file__).resolve().parent.parent / "results"


def upper_chain(points):
    """Strongly efficient vertex chain of the downward closed hull of points."""
    pts = [(Q(x), Q(y)) for x, y in points]
    A = max(p[0] for p in pts)
    B = max(p[1] for p in pts)
    x0 = max(p[0] for p in pts if p[1] == B)
    yA = max(p[1] for p in pts if p[0] == A)
    top = {}
    for x, y in pts:
        if x >= x0 and (x not in top or y > top[x]):
            top[x] = y
    cand = sorted(top.items())
    hull = []
    for p in cand:
        while len(hull) >= 2:
            (ox, oy), (ax, ay) = hull[-2], hull[-1]
            if (ax - ox) * (p[1] - oy) - (ay - oy) * (p[0] - ox) >= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return hull


class Problem:
    def __init__(self, chain):
        self.P = [(Q(x), Q(y)) for x, y in chain]
        self.A = self.P[-1][0]
        self.B = self.P[0][1]
        assert self.A > 0 and self.B > 0
        for (x, y), (a, b) in zip(self.P, self.P[1:]):
            assert a > x and b < y
        self.lines = [(y - b, a - x, (y - b) * x + (a - x) * y)
                      for (x, y), (a, b) in zip(self.P, self.P[1:])]
        for (i, j, _), (k, l, _) in zip(self.lines, self.lines[1:]):
            assert i * l < j * k, "slopes must strictly decrease"
        self.key = tuple(self.P)
        self._memo = {}

    @staticmethod
    def hull(points):
        return Problem(upper_chain(points))

    def has(self, p):
        x, y = p
        return (0 <= x <= self.A and 0 <= y <= self.B
                and all(i * x + j * y <= k for i, j, k in self.lines))

    def inside(self, other):
        """True if self is a subset of other."""
        return (self.A <= other.A and self.B <= other.B
                and all(other.has(p) for p in self.P))

    def height(self, x):
        return min([self.B] + [(k - i * x) / j for i, j, k in self.lines])

    def width(self, y):
        return min([self.A] + [(k - j * y) / i for i, j, k in self.lines])

    def vertices(self):
        """All vertices of the polygon, counterclockwise from the origin."""
        v = [(Q(0), Q(0)), (self.A, Q(0))]
        v += [p for p in reversed(self.P) if p not in v]
        if self.P[0][0] > 0:
            v.append((Q(0), self.B))
        return v

    def cut(self, a, b, c):
        """Intersection with the half-plane a*x + b*y <= c, a, b >= 0, c > 0."""
        a, b, c = Q(a), Q(b), Q(c)
        v = self.vertices()
        out = []
        for s, e in zip(v, v[1:] + v[:1]):
            fs, fe = a * s[0] + b * s[1] - c, a * e[0] + b * e[1] - c
            if fs <= 0:
                out.append(s)
            if (fs < 0 < fe) or (fe < 0 < fs):
                r = fs / (fs - fe)
                out.append((s[0] + r * (e[0] - s[0]), s[1] + r * (e[1] - s[1])))
        return Problem.hull(out)

    def shares(self, p):
        return p[0] / self.A, p[1] / self.B

    def gap(self, p):
        return abs(p[0] / self.A - p[1] / self.B)

    # ----- solutions ---------------------------------------------------
    def ks(self):
        """Kalai-Smorodinsky point: largest t with (tA, tB) in S."""
        if "ks" not in self._memo:
            t = min([Q(1)] + [k / (i * self.A + j * self.B) for i, j, k in self.lines])
            self._memo["ks"] = (t * self.A, t * self.B)
        return self._memo["ks"]

    def band_max(self, f):
        """R_f: maximizer of x*y over S intersected with the band gap <= f."""
        f = Q(f)
        if ("R", f) in self._memo:
            return self._memo["R", f]
        A, B = self.A, self.B
        cand = [p for p in self.P if self.gap(p) <= f]
        for (i, j, k), (l, _), (r, _) in zip(self.lines, self.P, self.P[1:]):
            for x in (k / (2 * i), A * (k + f * j * B) / (j * B + i * A),
                      A * (k - f * j * B) / (j * B + i * A)):
                if l <= x <= r:
                    p = (x, (k - i * x) / j)
                    if self.gap(p) <= f:
                        cand.append(p)
        best = max(cand, key=lambda p: p[0] * p[1])
        self._memo["R", f] = best
        return best

    def nash(self):
        return self.band_max(1)

    def capped(self, f=Q(1, 5), c=Q(43, 50)):
        """Rule M: R_f, moved further toward KS until the larger share is <= c."""
        key = ("M", f, c)
        if key in self._memo:
            return self._memo[key]
        p = self.band_max(f)
        x, y = self.shares(p)
        if max(x, y) <= c:
            out = p
        elif self.ks()[0] / self.A >= c:
            out = self.ks()
        elif x > c:
            X = self.A * c
            out = (X, self.height(X))
        else:
            Y = self.B * c
            out = (self.width(Y), Y)
        self._memo[key] = out
        return out


def change(S, T, p, q, lam):
    """max_i |p_i - q_i| / ((1 - lam) B_i(S) + lam B_i(T))."""
    lam = Q(lam)
    return max(abs(p[0] - q[0]) / ((1 - lam) * S.A + lam * T.A),
               abs(p[1] - q[1]) / ((1 - lam) * S.B + lam * T.B))


def grid_problems(N=6):
    """All problems whose efficient vertices have integer coordinates in 0..N."""
    def chains(P):
        yield P
        x, y = P[-1]
        for a, b in product(range(x + 1, N + 1), range(y)):
            if len(P) > 1:
                l, r = P[-2]
                if (y - b) * (x - l) <= (r - y) * (a - x):
                    continue
            yield from chains(P + [(a, b)])
    return [Problem(P) for y in range(1, N + 1) for x in range(N + 1)
            for P in chains([(x, y)]) if P[-1][0] > 0]


def G(x):
    return x * x * (1 - x) / (1 - x + x * x)


def H(t, f, lam):
    return t * (1 - t - f) / ((2 - t) * (1 - lam + lam * t))


class Report:
    """Prints lines and writes them to results/<name>.out."""
    def __init__(self, name):
        self.name, self.lines = name, []

    def __call__(self, *args):
        line = " ".join(str(a) for a in args)
        print(line, flush=True)
        self.lines.append(line)

    def save(self):
        RESULTS.mkdir(exist_ok=True)
        (RESULTS / (self.name + ".out")).write_text("\n".join(self.lines) + "\n",
                                                    encoding="utf-8", newline="\n")


def normalized(S, T, p, q):
    """Coordinates of the proof of Lemma 6, after relabeling so that u > x.

    Units with B(S) = (1, 1): p = (a, b), B(T) = (A, B), p = (Ax, By),
    q = (Au, Bv).  Returns a dict, or None if p == q.
    """
    if p == q:
        return None
    a, b = p[0] / S.A, p[1] / S.B
    A, B = T.A / S.A, T.B / S.B
    x, y = a / A, b / B
    u, v = q[0] / T.A, q[1] / T.B
    rS = S.nash()[0] / S.A
    rT = T.nash()[0] / T.A
    nash_right_of_p = rS > a        # p strictly left of outer Nash
    q_left_inner = u <= rT          # q at or left of inner Nash
    if u < x:                       # exchange the players
        a, b, A, B, x, y, u, v = b, a, B, A, y, x, v, u
        rS = S.nash()[1] / S.B
        rT = T.nash()[1] / T.B
        nash_right_of_p = rS > a
        q_left_inner = u <= rT
    return dict(a=a, b=b, A=A, B=B, x=x, y=y, u=u, v=v, g=u - x, h=y - v,
                p_left_of_nash=nash_right_of_p, q_left_of_inner_nash=q_left_inner)


def check_lemmas(S, T, p, q):
    """Lemma 6: inequalities (1), (2), (iii) and (iv) for the pair p, q."""
    d = normalized(S, T, p, q)
    if d is None:
        return None
    g, h, x, y, u, v, b, B = (d[k] for k in "g h x y u v b B".split())
    assert g > 0 and h > 0
    assert (1 - b) * g <= B * x * h          # outer chord, inequality (1)
    assert h * (1 - x) <= y * g              # inner chord, inequality (2)
    if not d["p_left_of_nash"]:
        assert h * x >= y * g                # p at or right of outer Nash
    if d["q_left_of_inner_nash"]:
        assert h * u <= v * g                # q at or left of inner Nash
    return d
