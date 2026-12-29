from functools import lru_cache

import sympy as s

n, L, H, Z, U, V = s.symbols("n L H Z U V")


# L=log n H=log(2pi) Z=zeta'(-1), U=log G(1/2), V=log 2
@lru_cache(None)
def S(a, b, c, r):
    a, b, c, r = map(s.sympify, [a, b, c, r])
    M = n - r

    def vals(A):
        if not A:
            return (0, 0, 0)
        y = A * M + c
        q = c / A - r
        log = (
            L
            + s.log(A).subs(s.log(2), V)
            + q / n
            - q**2 / (2 * n**2)
            + q**3 / (3 * n**3)
        )
        G = y**2 / 2 * log - s.Rational(3, 4) * y**2 + H * y / 2 - log / 12 + Z
        I = (
            y**3 / 6 * log
            - s.Rational(11, 36) * y**3
            + H * y**2 / 4
            - y * (log - 1) / 12
            + Z * y
        )
        D = y * log - y + H / 2 - 1 / (12 * A * n)
        return G, I, D

    g, i, d = vals(a)
    f, j, e = vals(a + b)
    if b:
        return s.expand((j - i) / b + (g + f) / 2 + b * (e - d) / 12)
    return s.expand((M + 1) * g)


def C(a):
    return {s.Rational(-1, 2): U, s.Rational(1, 2): U + (H - V) / 2, 0: 0}[a]


def D(a, b, c, d, e, r):
    # sum log D_(a*m + b*j)(c,d*j+e)
    ret = (
        S(a, b, 1, r)
        + S(a, b, 1 + c, r)
        + S(a, d + b, 1 + e, r)
        + S(a, d + b, 1 + c + e, r)
        - S(2 * a, 2 * b + d, c + e + 2, r)
        - (n - r + 1) * C(c)
    )
    if d:
        ret -= S(0, d, e, r)
    else:
        ret -= (n - r + 1) * C(e)
    return s.expand(ret)


def block(i, j):
    a, b = (s.Rational(2 * z - 1, 2) for z in [i, j])
    r = i + j

    def W(a, b):
        return D(0, 1, a, 0, b, r)

    def T(a, b):
        return D(1, -1, a, 2, 1 + b, r)

    return s.expand(W(a, 0) - W(a, a) - W(b, b) + T(a, b + a) + T(b, a + b) - T(a, b))


if __name__ == "__main__":
    f = sum(block(i, j) for i in [0, 1] for j in [0, 1])
    target = [
        2 * H - 2 * L / 3 + 8 * U - 2 * V / 3 - 4 * Z - 1,
        4 * V - 4,
        8 * V / 3 - s.Rational(8, 3),
    ]
    for i, term in enumerate(target, 1):
        if s.expand(f.coeff(n, i) - term) != 0:
            raise ArithmeticError
        print("n^", i, s.simplify(f.coeff(n, i)))
    reduced = s.expand(f.coeff(n, 1).subs(U, V / 24 - (H - V) / 4 + 3 * Z / 2))
    N = 2 * n + 1
    result = s.expand(
        (V - 1) * N**3 / 3 - N * (L + V) / 3 + N * (s.Rational(1, 2) + V / 6 + 4 * Z)
    )
    if s.expand(result.coeff(n, 1) - reduced) != 0:
        raise ArithmeticError
    print("shift to N=2n+1 passed")
