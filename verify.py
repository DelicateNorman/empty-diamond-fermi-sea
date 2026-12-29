"""Ball enclosures for the remainder in log hole probability."""

import json
from pathlib import Path

from flint import arb, arb_mat, ctx

ctx.prec = 1024
SCALE = 10**12


def remainder(n):
    N = arb(2 * n + 1)
    Z = arb(1) / 12 - arb.const_glaisher().log()
    h = arb(2).log()
    C = arb_mat(
        [[2 / (arb.pi() * (2 * j - 2 * k - 1)) for k in range(n)] for j in range(n + 1)]
    )
    vals = (C.transpose() * C).eig(multiple=True)
    if len(vals) != n or not all(x.imag.contains(0) and 0 < x.real < 1 for x in vals):
        raise ArithmeticError
    S = [x.real for x in vals]
    logp = -((n + 1) ** 2 + n * n) * h + sum((1 - x * y).log() for x in S for y in S)
    return (
        logp - (h - 1) * N**3 / 3 + N * N.log() / 3 - N * (arb(1) / 2 + h / 6 + 4 * Z)
    )


def ok(cert, data):
    if type(cert) is not dict or cert.keys() != data.keys():
        return False
    for k, r in data.items():
        p = cert[k]
        if type(p) is not list or len(p) != 2 or any(type(x) is not int for x in p):
            return False
        if not (p[0] + 1 == p[1] and p[0] < r * SCALE < p[1]):
            return False
    return True


def table():
    return {str(n): remainder(n) for n in (1, 2, 4, 8, 16, 32, 64)}


if __name__ == "__main__":
    values = table()
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    if not ok(cert, values):
        raise ArithmeticError
    for k, p in cert.items():
        print("radius", k, p, "in 10^-12")
        for delta in [-1, 1]:
            if ok({**cert, k: [x + delta for x in p]}, values):
                raise ArithmeticError
    print("fourteen shifted bounds rejected")
