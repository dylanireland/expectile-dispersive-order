"""Checks the examples and the inequality of the paper in exact rational numbers.

The expectile of X at the level u is the number t with u E(X-t)_+ = (1-u) E(t-X)_+.
Y is more dispersed than X if every difference of quantiles of Y is at least the one of X.
Needs Python 3.8 or later and no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import os
import random
from fractions import Fraction as Q

HALF = Q(1, 2)


def balance(law, u, t):
    """u E(X-t)_+ - (1-u) E(t-X)_+ for a law given as a list of (value, probability)."""
    return sum(p * (x - t) * (u if x > t else 1 - u) for x, p in law)


def expectile(law, u):
    """The balance is linear between neighboring values and strictly decreasing, so the zero is found exactly."""
    for (a, _), (b, _) in zip(law, law[1:]):
        left, right = balance(law, u, a), balance(law, u, b)
        if left >= 0 >= right:
            return a + (b - a) * left / (left - right)
    raise ValueError("no zero")


def more_dispersed(x, y):
    """Laws with the same probabilities: compare the gaps between neighboring values."""
    same = [p for _, p in x] == [p for _, p in y]
    return same and all(x[i + 1][0] - x[i][0] <= y[i + 1][0] - y[i][0] for i in range(len(x) - 1))


def factor(u, v):
    """The factor of Theorem 1.1."""
    if v < HALF:
        return v / (1 - v)
    if u > HALF:
        return (1 - u) / u
    return Q(1)


def upper(pieces, t):
    """E(X-t)_+ for a density that is constant on pieces."""
    total = Q(0)
    for a, b, h in pieces:
        if b > t:
            c = max(a, t)
            total += h * ((b - t) ** 2 - (c - t) ** 2) / 2
    return total


def lower(pieces, t):
    """E(t-X)_+ for a density that is constant on pieces."""
    return upper([(-b, -a, h) for a, b, h in pieces], -t)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "examples.json")) as handle:
        data = json.load(handle)

    # 1. three values
    d = data["three_values"]
    probs = [Q(p) for p in d["probabilities"]]
    x = list(zip([Q(s) for s in d["X"]], probs))
    y = list(zip([Q(s) for s in d["Y"]], probs))
    levels = [Q(s) for s in d["levels"]]
    assert sum(probs) == 1 and more_dispersed(x, y)
    ex, ey = [expectile(x, u) for u in levels], [expectile(y, u) for u in levels]
    assert ex == [Q(s) for s in d["expectiles_X"]] and ey == [Q(s) for s in d["expectiles_Y"]]
    assert ex[1] - ex[0] > ey[1] - ey[0]
    print("three values: between the levels %s and %s the range is %s for X and %s for Y" % (levels[0], levels[1], ex[1] - ex[0], ey[1] - ey[0]))

    # 2. densities
    d = data["densities"]
    px = [tuple(Q(s) for s in piece) for piece in d["X"]]
    py = [tuple(Q(s) for s in piece) for piece in d["Y"]]
    for pieces in (px, py):
        assert sum(h * (b - a) for a, b, h in pieces) == 1 and all(h > 0 for _, _, h in pieces)
        assert all(pieces[i][1] == pieces[i + 1][0] for i in range(len(pieces) - 1))
    stretched = [(a * (2 if a > 0 else 1), b * (2 if b > 0 else 1), h / (2 if b > 0 else 1)) for a, b, h in px]
    assert stretched == py
    u, v = (Q(s) for s in d["levels"])
    s = Q(d["separating_number"])

    def g(pieces, level, t):
        return level * upper(pieces, t) - (1 - level) * lower(pieces, t)

    assert (upper(px, Q(0)), lower(px, Q(0)), upper(py, Q(0)), lower(py, Q(0))) == (6, 2, 12, 2)
    assert g(px, v, Q(0)) == 0 and g(py, u, Q(0)) == 0
    assert (lower(px, -s), upper(px, -s)) == (Q(121, 80), Q(681, 80)) and g(px, u, -s) < 0
    assert (upper(py, s), lower(py, s)) == (Q(52441, 4640), Q(19961, 4640)) and g(py, v, s) < 0
    assert g(px, u, Q(-33865, 10000)) > 0 > g(px, u, Q(-33864, 10000))
    assert g(py, v, Q(24276, 10000)) > 0 > g(py, v, Q(24277, 10000))
    print("densities: e_X(%s) = 0, e_X(%s) = -3.386... < -%s, e_Y(%s) = 0, e_Y(%s) = 2.427... < %s" % (v, u, s, u, v, s))

    # 3. the examples of Section 3 for many pairs of levels, and their mirror images
    pairs = 0
    for den in range(3, 17):
        for i in range(1, den):
            for j in range(i + 1, den):
                u, v = Q(i, den), Q(j, den)
                if v >= HALF:
                    break
                for q in (Q(1, 10), Q(1, 100), Q(1, 10 ** 6)):
                    probs = [q, 1 - 2 * q, q]
                    x = list(zip([Q(-1), Q(0), (1 - v) / v], probs))
                    y = list(zip([Q(-1), Q(0), (1 - u) / u], probs))
                    assert more_dispersed(x, y)
                    dx, dy = expectile(x, v) - expectile(x, u), expectile(y, v) - expectile(y, u)
                    assert dy / dx == v * (u * (1 - 2 * q) + q) / (u * ((1 - v) * (1 - 2 * q) + q)) > factor(u, v)
                    mx, my = [(-a, p) for a, p in reversed(x)], [(-a, p) for a, p in reversed(y)]
                    assert more_dispersed(mx, my) and factor(1 - v, 1 - u) == factor(u, v)
                    assert expectile(mx, 1 - u) - expectile(mx, 1 - v) == dx and expectile(my, 1 - u) - expectile(my, 1 - v) == dy
                assert dy / dx - factor(u, v) < Q(1, 1000)
                pairs += 1
    print("best factor: %d pairs of levels below 1/2 and as many above" % pairs)

    # 4. the inequality of Theorem 1.1 on random laws
    rnd = random.Random(20261224)
    smallest = {}
    for _ in range(15000):
        n = rnd.randint(2, 6)
        w = [rnd.choice((1, 1, 2, 5, 30)) for _ in range(n)]
        probs = [Q(k, sum(w)) for k in w]
        x, y = [Q(0)], [Q(rnd.randint(-9, 9))]
        for _ in range(n - 1):
            gap = Q(rnd.randint(1, 40), rnd.randint(1, 9))
            x.append(x[-1] + gap)
            y.append(y[-1] + gap + rnd.choice((Q(0), Q(0), Q(rnd.randint(0, 40), rnd.randint(1, 9)))))
        x, y = list(zip(x, probs)), list(zip(y, probs))
        a, b = sorted(rnd.sample(range(1, 40), 2))
        u, v = Q(a, 40), Q(b, 40)
        quotient = (expectile(y, v) - expectile(y, u)) / (expectile(x, v) - expectile(x, u))
        assert more_dispersed(x, y) and quotient >= factor(u, v)
        side = "below 1/2" if v < HALF else "above 1/2" if u > HALF else "both sides"
        smallest[side] = min(smallest.get(side, Q(10)), quotient)
    print("inequality: 15000 random pairs, smallest quotients " + ", ".join("%s %.3f" % (k, smallest[k]) for k in sorted(smallest)))
    assert smallest["both sides"] >= 1 > max(smallest["below 1/2"], smallest["above 1/2"])
    print("CONFIRMED")


main()
