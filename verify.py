"""Exact rank comparisons and Arb enclosures for the marginal work."""

from flint import arb as R, ctx
from math import comb
import json, sys

ctx.prec = 224
phi = (1 + R(5).sqrt()) / 2


def need(test):
    if not test:
        raise ValueError("uncertified claim")


def thermo(beta):
    x = (-beta).exp()
    y = (-beta * phi).exp()
    z = 1 + x + y
    e = (x + y * phi) / z
    v = (x + y * phi**2) / z - e**2
    return z.log() + beta * e, e, x * y / (z**3 * v)


def constants():
    lo = R("1.491547063706684")
    hi = R("1.491547063706685")
    need(thermo(lo)[0] > R(2).log() and thermo(hi)[0] < R(2).log())
    beta = lo.union(hi)
    _, e, tau = thermo(beta)
    need(0 < e and e < 1 and beta > R("1.49"))
    pi = R.pi()
    modes = [(1, 0, 211), (0, 1, 166), (1, 1, 83), (-1, 1, 83)]
    for a, b, num in modes:
        q = (a + phi * b) / 3
        r2 = R(9) / 5 * (a - b / phi) ** 2
        coeff = beta * (-2 * pi * pi * tau * r2).exp() / (2 * pi * pi * q * q)
        need(q > 0 and 1000 * coeff > num)
        print("mode", a, b, coeff.str(11))
    first = R(16 * 377) / 1000
    second = R(9 * 149) / 200
    need(
        first * second / (9 * (first + second)) > R("0.35")
        and 1 / (2 * beta) < R("0.35")
    )
    print("beta", beta.str(12), "mean energy", e.str(12), "tau", tau.str(12))
    return e


def below(i, j):
    # sign of 2*(i+phi*j)=(2i+j)+sqrt(5)*j
    a = 2 * i + j
    if j == 0:
        return a < 0
    if j > 0:
        return a < 0 and a * a > 5 * j * j
    return a < 0 or a * a < 5 * j * j


def passive(n, level):
    need(
        type(level) is list
        and len(level) == 2
        and all(type(a) is int and a >= 0 for a in level)
    )
    x, y = level
    need(x + y <= n)
    rank = 2**n
    count = i1 = i2 = 0
    for j in range(n + 1):
        if not below(-x, j - y):
            break
        weight = comb(n, j)
        for i in range(n - j + 1):
            if not below(i - x, j - y):
                break
            count += weight
            i1 += weight * i
            i2 += weight * j
            weight = weight * (n - j - i) // (i + 1)
    rem = rank - count
    need(0 < rem <= comb(n, x) * comb(n - x, y))
    return (i1 + rem * x + phi * (i2 + rem * y)) / rank


def check(data, e):
    need(type(data) is list and len(data) == 321)
    ans = [passive(i + 1, v) for i, v in enumerate(data)]
    values = [e + a - b for a, b in zip(ans, ans[1:])]
    need(all(d > 0 or d < 0 for d in values))
    return values


if __name__ == "__main__":
    e = constants()
    with open(sys.argv[1] if len(sys.argv) > 1 else "levels.json") as f:
        values = check(json.load(f), e)
    print("321 cutoffs and 320 signs certified")
    print("positive increments above slope", sum(d > 0 for d in values))
    print("R_320", sum(d for d in values if d > 0).str(12))
    for n in [1, 10, 100, 219, 320]:
        print("n", n, "n D_n", (n * values[n - 1]).str(11))
