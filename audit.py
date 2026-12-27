"""Independent numerical tests using spherical coordinates and spherical harmonics."""

import json
from fractions import Fraction
import numpy as np
from scipy.special import roots_legendre, spherical_jn, sph_harm_y
from scipy.optimize import brentq
from scipy.integrate import quad


def spectral():
    for j in (1, 2):
        k = brentq(lambda x: spherical_jn(j, x, derivative=True), 1.0, 4.0)
        print("Neumann", j, k, k * k)
        if j == 1:
            assert 2.08157 < k < 2.08158

            def moment(a, b):
                return quad(
                    lambda r: 3 * r ** (a + 2) * spherical_jn(1, k * r) ** b, 0, 1
                )[0]

            N = moment(0, 2)
            c = moment(1, 1) * np.sqrt(5 / (3 * N))
            d = moment(0, 4) / N**2 - 1
            print("norm, squared overlap, excess", N, c * c, d)
            assert c > 0.994 and 0.075 < d < 1 / 9
        else:
            assert k * k > 11.1


def candidate(X):
    x, y, z = X
    i, j, k = x * x, y * y, z * z
    p = (
        2.66
        - 1.85 * k
        + 0.62 * k * k
        - 2.95 * j
        + 2 * j * k
        + 1.47 * j * j
        + 0.15 * i
        - 0.33 * i * k
        - 0.06 * i * j
        - 0.45 * i * i
    )
    q = (
        3.31
        - 1.99 * k
        + 0.54 * k * k
        - 3.16 * j
        + 1.82 * j * k
        + 1.39 * j * j
        + 0.02 * i
        - 0.35 * i * k
        - 0.07 * i * j
        - 0.43 * i * i
    )
    angle = np.sqrt((z * p) ** 2 + (y * q) ** 2)
    return np.array(
        [np.cos(angle), -z * p * np.sinc(angle / np.pi), y * q * np.sinc(angle / np.pi)]
    )


def check(n):
    with open("field.json") as f:
        rows = json.load(f)

    def field(X):
        x, y, z = X
        return np.array(
            [
                sum(float(Fraction(c)) * x**i * y**j * z**k for i, j, k, c in row)
                for row in rows
            ]
        )

    z, w = roots_legendre(n)
    phi, t = np.meshgrid(np.arange(2 * n) * np.pi / n, np.arccos(z))
    angle_w = np.repeat(w / (4 * n), 2 * n)
    phi, t = phi.ravel(), t.ravel()
    X = np.array([np.sin(t) * np.cos(phi), np.sin(t) * np.sin(phi), np.cos(t)])
    flux = np.sum(field(X) * X, axis=0)
    exterior = 0.0
    for ell in range(10):
        for m in range(-ell, ell + 1):
            q = angle_w @ (flux * sph_harm_y(ell, m, t, phi))
            exterior += 12 * np.pi * abs(q) ** 2 / (ell + 1)
    assert abs(exterior - 0.032244868738820785) < 2e-12
    xyz = (X[:, :, None] * (1 + z) / 2).reshape(3, -1)
    weights = np.outer(angle_w, 3 * w * (1 + z) ** 2 / 8).ravel()
    M = candidate(xyz)
    assert np.max(abs(np.sum(M * M, axis=0) - 1)) < 1e-13
    g = sum(
        np.sum((candidate(xyz + 1e-16j * e[:, None]).imag * 1.0e16) ** 2, axis=0)
        for e in np.eye(3)
    )
    exchange = weights @ g
    axial = weights @ (M[2] ** 2)
    stray = 3 * (np.sum((M - field(xyz)) ** 2, axis=0) @ weights + exterior)
    print(n, exchange, axial, exterior, stray, "axial mean", weights @ M[2])
    return np.array([exchange, axial, stray])


spectral()
a = check(18)
b = check(28)
assert max(abs(b - a)) < 1e-7
assert (
    5.23037 < b[0] < 5.23039 and 0.47212 < b[1] < 0.47213 and 0.15141 < b[2] < 0.15142
)
