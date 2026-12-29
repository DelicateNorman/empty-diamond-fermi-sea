"""Independent real-space tests and a triangular monomial check."""

import json
from functools import lru_cache
from pathlib import Path

import mpmath as mp

mp.mp.dps = 72


@lru_cache(None)
def entry(x, y):
    # Integral over the occupied diamond. Integrate out the second angle.
    if y == 0:
        return mp.quad(lambda u: mp.cos(x * u) * (mp.pi - u), [0, mp.pi]) / mp.pi**2
    return (
        mp.quad(lambda u: mp.cos(x * u) * mp.sin((mp.pi - u) * y) / y, [0, mp.pi])
        / mp.pi**2
    )


def direct(n):
    sites = [
        (x, y)
        for x in range(-n, n + 1)
        for y in range(-n, n + 1)
        if abs(x) + abs(y) <= n
    ]
    M = mp.matrix([[entry(abs(x - u), abs(y - v)) for u, v in sites] for x, y in sites])
    return mp.log(mp.det(mp.eye(len(M)) - M))


def logD(k, a, b):
    G = lambda x: mp.log(mp.barnesg(x))
    return (
        G(k + 2)
        + G(k + a + 2)
        + G(k + b + 2)
        + G(k + a + b + 2)
        - G(a + 1)
        - G(b + 1)
        - G(2 * k + a + b + 3)
    )


def triangle(m, a, b, c):
    pairs = [(i, j) for i in range(m + 1) for j in range(m + 1 - i)]

    def term(i, j):
        return mp.beta(b + j + 1, 1) * mp.beta(a + i + 1, b + c + j + 2)

    matrix = mp.matrix([[term(i + k, j + l) for k, l in pairs] for i, j in pairs])
    formula = sum(
        logD(j, b, 0) + logD(m - j, a, 2 * j + 1 + b + c) for j in range(m + 1)
    )
    if abs(mp.log(mp.det(matrix)) - formula) > mp.mpf("1e-42"):
        raise ArithmeticError


if __name__ == "__main__":
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    for n in [1, 2, 4, 8]:
        N = 2 * n + 1
        p = direct(n)
        r = p - (
            (mp.log(2) - 1) * N**3 / 3
            - N * mp.log(N) / 3
            + N * (mp.mpf("0.5") + mp.log(2) / 6 + 4 * mp.diff(mp.zeta, -1))
        )
        lo, hi = cert[str(n)]
        if not lo < r * 10**12 < hi:
            raise ArithmeticError
    print("angular integration and site determinants passed at four radii")
    for m in (1, 4, 6):
        for a in [-0.5, 0.5]:
            for b in [-0.5, 0.5]:
                for c in [-1, 0, 1]:
                    triangle(m, a, b, c)
    print("36 direct beta moment matrices passed")
