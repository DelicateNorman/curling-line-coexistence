"""Rational enclosures of the first Neumann cluster and dimensionless constants."""

from flint import fmpq as Q, fmpq_poly as P
from math import comb


def series(ell, n=11, deriv=True):
    c = Q(1)
    coeff = []
    for j in range(n + 1):
        coeff.append(c * ((ell + 2 * j) if deriv else 1))
        c /= -2 * (j + 1) * (2 * ell + 2 * j + 3)
    return P(coeff)


def lower_positive(f, a, b):
    g = f(P([a, b - a]))
    n = g.degree()
    values = [
        sum(g[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    ]
    assert min(values) > 0
    return float(min(values))


def moment(f):
    return sum(3 * v / (i + 3) for i, v in enumerate(f.coeffs()))


def certify():
    low, high = Q(208157, 100000), Q(208158, 100000)
    end = Q(111, 10)
    assert low**2 > Q(433, 100) and high**2 < Q(434, 100)
    print(
        "l=1 Bernstein margins",
        lower_positive(series(1), 0, low**2),
        lower_positive(-series(1, 12), high**2, end),
    )
    print(
        "l=0 and 2 margins",
        lower_positive(series(1, deriv=False), 0, end),
        lower_positive(series(2), 0, end),
    )
    # Between low and high the scaled derivative is strictly decreasing.
    print("uniqueness", lower_positive(-series(1, 12).derivative(), low**2, high**2))
    assert end > Q(255, 100) * high**2
    x = P([0, 1])

    def bounds(n):
        return sum(
            v
            * x ** (2 * i + 1)
            * (high if (v > 0) == (n % 2 == 0) else low) ** (2 * i + 1)
            / 3
            for i, v in enumerate(series(1, n, False).coeffs())
        )

    lo, hi = bounds(11), bounds(12)
    lower_positive(lo // x, 0, 1)
    left, right = moment(lo**2), moment(hi**2)
    c2 = Q(5, 3) * moment(x * lo) ** 2 / right
    d1 = moment(lo**4) / right**2 - 1
    d2 = moment(hi**4) / left**2 - 1
    print(
        "norm",
        float(left),
        float(right),
        "overlap squared lower",
        float(c2),
        "fourth excess",
        float(d1),
        float(d2),
    )
    assert c2 > Q(994, 1000) ** 2 and 1 - c2 < Q(11, 100) ** 2
    assert Q(75, 1000) < d1 < d2 < Q(1, 9)
    assert 3 * hi(1) ** 2 < 4 * left


certify()
