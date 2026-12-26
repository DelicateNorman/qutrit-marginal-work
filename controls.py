"""False certificates and an independent enumeration of product states."""

import json
from itertools import product
from math import sqrt
from verify import check, passive, need


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise RuntimeError("false claim accepted")


if __name__ == "__main__":
    with open("levels.json") as f:
        data = json.load(f)
    for n in range(1, 11):
        exact = passive(n, data[n - 1])
        spec = sorted(sum(x) for x in product([0.0, 1.0, (1 + sqrt(5)) / 2], repeat=n))
        mean = sum(spec[: 2**n]) / 2**n
        need(abs(float(exact) - mean) < 1e-11)
    print("full product-state spectra n=1..10 agree to 1e-11")
    for shape in [None, {}, [], data[:-1], data + [data[0]]]:
        reject(check, shape, None)
    for v in [[0], None, [0, 0, 0], [1, 2.0], [False, 1], [-1, 5], [17, 2]]:
        reject(passive, 12, v)
    for n in [2, 17, 64, 121, 219, 320, 321]:
        i, j = data[n - 1]
        reject(passive, n, [i + 1, j])
        reject(passive, n, [0, 0])
    print("26 malformed or wrong cutoff certificates rejected")
