"""Rational upper certificate on the curling line, including the exterior."""

from flint import fmpq as Q, fmpq_mpoly_ctx
from math import factorial as fac, prod
from functools import lru_cache
import json

ring = fmpq_mpoly_ctx.get(["x", "y", "z"])
x, y, z = xyz = ring.gens()
zero = x * 0


@lru_cache(None)
def df(n):
    return prod(range(n, 0, -2))


def avg(p, surface=False):
    result = Q(0)
    for a, c in p.terms():
        i, j, k = map(int, a)
        if (i | j | k) & 1:
            continue
        result += c * Q(
            3 * df(i - 1) * df(j - 1) * df(k - 1), df(i + j + k + (1 if surface else 3))
        )
    return result


def poisson(q):
    parts = {}
    for a, v in q.terms():
        n = sum(map(int, a))
        parts.setdefault(n, {})[tuple(map(int, a))] = v
    out = zero
    for n, part in parts.items():
        c = []
        f = ring.from_dict(part)
        for ell in range(n, -1, -2):
            r = Q(1, ell + 1)
            s = 1
            for j, b in enumerate(c):
                r -= b * s
                h = n - 2 * j
                s *= (h - ell) * (h + ell + 1)
            c.append(r / s)
            out += f * c[-1]
            f = sum(f.derivative(i).derivative(i) for i in range(3))
    return out


def field(rows):
    w = []
    for row in rows:
        rowdict = {(i, j, k): Q(q) for i, j, k, q in row}
        assert len(row) == len(rowdict)
        w.append(ring.from_dict(rowdict))
    assert len(w) == 3 and all(f.total_degree() <= 8 for f in w)
    assert sum(f.derivative(i) for i, f in enumerate(w)) == 0
    flux = sum(f * u for f, u in zip(w, xyz))
    assert avg(flux, True) == 0
    inside = avg(sum(f * f for f in w))
    outside = avg(flux * poisson(flux), True)
    assert 0 < inside < 1 and outside > 0
    return w, inside, outside


def vortex():
    X, Y, Z = x * x, y * y, z * z
    basis = [1, Z, Z**2, Y, Y * Z, Y**2, X, X * Z, X * Y, X**2]
    f = [266, -185, 62, -295, 200, 147, 15, -33, -6, -45]
    g = [331, -199, 54, -316, 182, 139, 2, -35, -7, -43]
    return tuple(
        mult * sum(a * b for a, b in zip(row, basis)) / 100
        for mult, row in [(-z, f), (y, g)]
    )


def simplex_upper(v, n):
    # Homogenize with the slack coordinate at degree n in x^2,y^2,z^2.
    r4 = fmpq_mpoly_ctx.get(["X", "Y", "Z", "T"])
    X, Y, Z, T = r4.gens()
    s = X + Y + Z + T
    R = 0 * X
    for a, c in v.terms():
        i, j, k = map(int, a)
        assert not ((i | j | k) & 1) and i + j + k <= 2 * n
        R += (
            c
            * X ** (i // 2)
            * Y ** (j // 2)
            * Z ** (k // 2)
            * s ** (n - (i + j + k) // 2)
        )
    return max(
        [Q(0)] + [c * prod(fac(int(q)) for q in a) / fac(n) for a, c in R.terms()]
    )


def stats(n=9):
    with open("field.json") as file:
        w, inside, outside = field(json.load(file))
    a, b = vortex()
    v = a * a + b * b
    assert simplex_upper(v, 5) <= 4
    G = sum(f.derivative(i) ** 2 for f in (a, b) for i in range(3))
    J = sum((v.derivative(i) / 2) ** 2 for i in range(3))
    power = 1 + zero
    pair = Q(0)
    exchange = Q(0)
    axial = Q(0)

    def s(j):
        return Q(2 * (-4) ** j, fac(2 * j + 2))

    for j in range(n + 1):
        pair += Q((-1) ** j, fac(2 * j)) * avg(
            power * (w[0] + (w[1] * a + w[2] * b) / (2 * j + 1))
        )
        exchange += avg(power * (s(j) * G - s(j + 1) * J))
        axial += s(j) * avg(power * b * b)
        power *= v
    ek = 4 ** (n + 1)
    exchange += ek * (abs(s(n + 1)) * avg(G) + abs(s(n + 2)) * avg(J))
    axial -= ek * abs(s(n + 1)) * avg(b * b)
    pair -= Q(2 * ek, fac(2 * n + 2))
    stray = 3 * (1 - 2 * pair + inside + outside)
    return exchange, axial, stray, inside, outside, pair


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exchange, axial, stray, inside, outside, pair = stats()
    for name, b in zip(
        [
            "exchange upper",
            "axial lower",
            "stray upper",
            "inside",
            "outside",
            "pair lower",
        ],
        [exchange, axial, stray, inside, outside, pair],
    ):
        print(name, float(b))
    assert exchange < Q(5231, 1000) and axial > Q(472, 1000) and stray < Q(1515, 10000)
    upper = Q(47, 100) * exchange / Q(433, 100) + Q(53, 100) * (1 - axial) + stray
    assert upper < Q(99914, 100000)
    print("energy upper", float(upper))
