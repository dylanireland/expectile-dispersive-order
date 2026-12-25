"""Second check, with another method and no code from verify.py.

A law is given by the derivative q(p) of its quantile function on a grid of (0,1). Then Y is more dispersed than X exactly if q_Y >= q_X,
E(t-X)_+ = int_0^p r q(r) dr and E(X-t)_+ = int_p^1 (1-r) q(r) dr for t = F^{-1}(p), and e(v) - e(u) is an integral of q.
The density is log-concave exactly if 1/q is concave. Floating point numbers, midpoint rule.
Needs Python 3.8 or later and no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import math
import random


def expectile_range(q, u, v):
    """e(v) - e(u). q is constant on n cells of equal length, so all integrals over cells are exact polynomials."""
    n = len(q)
    h = 1.0 / n
    low = [0.0]
    for i in range(n):
        low.append(low[-1] + q[i] * h * (i + 0.5) * h)
    high = [0.0] * (n + 1)
    for i in range(n - 1, -1, -1):
        high[i] = high[i + 1] + q[i] * h * (1 - (i + 0.5) * h)

    def place(level):
        a, b = 0, n
        while b - a > 1:
            m = (a + b) // 2
            if level * high[m] > (1 - level) * low[m]:
                a = m
            else:
                b = m
        s, e = a * h, (a + 1) * h
        for _ in range(60):
            m = (s + e) / 2
            lo = low[a] + q[a] * (m * m - (a * h) ** 2) / 2
            hi = high[a + 1] + q[a] * ((1 - m) ** 2 - (1 - (a + 1) * h) ** 2) / 2
            if level * hi > (1 - level) * lo:
                s = m
            else:
                e = m
        return a, (s + e) / 2

    (i, p), (j, r) = place(u), place(v)
    if i == j:
        return q[i] * (r - p)
    return q[i] * ((i + 1) * h - p) + h * sum(q[i + 1:j]) + q[j] * (r - j * h)


def factor(u, v):
    return v / (1 - v) if v < 0.5 else (1 - u) / u if u > 0.5 else 1.0


def concave(rnd, n):
    """A random positive concave function on the grid, as a minimum of a few linear functions."""
    lines = []
    for _ in range(rnd.randint(1, 5)):
        a, b = 10 ** rnd.uniform(-3, 1), 10 ** rnd.uniform(-3, 1)
        lines.append((a, b))
    return [min(a + (b - a) * (i + 0.5) / n for a, b in lines) for i in range(n)]


def main():
    rnd = random.Random(5)

    # 1. the pair with densities, u = 1/7, v = 1/4: probabilities 35/360, 29/72, 93/232, 115/1160 on the four pieces
    n = 72 * 232
    cuts = [35 / 360, 0.5, 0.5 + 93 / 232, 1.0]
    qx, qy = [], []
    for i in range(n):
        p = (i + 0.5) / n
        k = sum(p > c for c in cuts)
        qx.append([360, 72 / 29, 232 / 93, 1160][k])
        qy.append(qx[-1] * (2 if k >= 2 else 1))
    dx, dy = expectile_range(qx, 1 / 7, 1 / 4), expectile_range(qy, 1 / 7, 1 / 4)
    assert abs(dx - (108 - 24 * math.sqrt(19))) < 1e-3 and abs(dy - (math.sqrt(10565280) - 3248)) < 1e-3
    print("densities: ranges %.4f and %.4f" % (dx, dy))
    assert dx > 3 > dy

    # 2. known expectiles as a test of the method: the uniform law on (0,1) has e(u) = sqrt(u)/(sqrt(u)+sqrt(1-u))
    for u, v in ((0.1, 0.2), (0.3, 0.9), (0.6, 0.7)):
        want = [math.sqrt(w) / (math.sqrt(w) + math.sqrt(1 - w)) for w in (u, v)]
        assert abs(expectile_range([1.0] * 100, u, v) - (want[1] - want[0])) < 1e-9

    # 3. Theorem 1.1 for random laws with step functions q. Every second law is of the kind of Section 2: a short interval that carries
    # much probability, a longer interval on each side, and Y is stretched on the right side. The levels are close to the levels at which
    # the expectiles of X and Y pass the short interval. The other laws and levels are arbitrary.
    worst, smaller, cases, n = 9.0, 0, 0, 120
    for k in range(4000):
        if k % 2:
            i, j = rnd.randint(3, 40), rnd.randint(80, 117)
            s, t, c = 10 ** rnd.uniform(-1, 1), 10 ** rnd.uniform(-1, 1), 1 + 10 ** rnd.uniform(-1, 1)
            x = [s] * i + [10 ** rnd.uniform(-4, -1)] * (j - i) + [t] * (n - j)
            y = x[:j] + [t * c] * (n - j)
            low, high = s * i * i, t * (n - j) ** 2
            u, v = low / (low + c * high) * rnd.uniform(0.8, 1.1), low / (low + high) * rnd.uniform(0.9, 1.2)
            if rnd.random() < 0.5:
                x, y, u, v = x[::-1], y[::-1], 1 - v, 1 - u
        else:
            steps = [(10 ** rnd.uniform(-4, 1), rnd.choice((1, 1, 1 + 10 ** rnd.uniform(-1, 2)))) for _ in range(rnd.choice((3, 6, 12)))]
            x = [steps[i * len(steps) // n][0] for i in range(n)]
            y = [steps[i * len(steps) // n][0] * steps[i * len(steps) // n][1] for i in range(n)]
            u, v = sorted((rnd.uniform(0.01, 0.99), rnd.uniform(0.01, 0.99)))
        if not 0.005 < u < v - 0.005 < 0.99:
            continue
        ratio = expectile_range(y, u, v) / expectile_range(x, u, v)
        assert ratio > factor(u, v) * (1 - 1e-7), (u, v, ratio)
        if not u <= 0.5 <= v:
            worst = min(worst, ratio / factor(u, v))
        smaller += ratio < 1 - 1e-6
        cases += 1
    print("Theorem 1.1: %d pairs, the range of Y is smaller in %d of them, smallest quotient divided by the factor %.3f" % (cases, smaller, worst))
    assert smaller > 100

    # 4. Theorem 1.2: only one of the two densities is log-concave, the other law is arbitrary
    n, cases = 400, 0
    smallest = {"X": 9.0, "Y": 9.0}
    for _ in range(3000):
        q = [1 / s for s in concave(rnd, n)]
        steps = [rnd.choice((0.0, 0.0, 10 ** rnd.uniform(-2, 3))) for _ in range(rnd.randint(1, 20))]
        change = [1 + steps[i * len(steps) // n] for i in range(n)]
        which = rnd.choice("XY")
        if which == "X":
            x, y = q, [a * c for a, c in zip(q, change)]
        else:
            x, y = [a / c for a, c in zip(q, change)], q
        u, v = sorted((rnd.uniform(0.005, 0.995), rnd.uniform(0.005, 0.995)))
        if v - u < 0.005:
            continue
        ratio = expectile_range(y, u, v) / expectile_range(x, u, v)
        assert ratio > 1 - 1e-4, (which, u, v, ratio)
        smallest[which] = min(smallest[which], ratio)
        cases += 1
    print("Theorem 1.2: %d pairs, smallest quotient %.5f (X log-concave) and %.5f (Y log-concave)" % (cases, smallest["X"], smallest["Y"]))
    print("CONFIRMED")


main()
