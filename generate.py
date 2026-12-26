"""Generate candidate rank cutoffs via sorted shells. Verification uses no sort."""

from math import comb, sqrt
import json, sys


def generate(nmax):
    phi = (1 + sqrt(5)) / 2
    levels = sorted(
        (i + phi * j, i, j) for i in range(nmax + 1) for j in range(nmax + 1 - i)
    )
    result = []
    for n in range(1, nmax + 1):
        target = 2**n
        for _, i, j in levels:
            if i + j > n:
                continue
            target -= comb(n, i) * comb(n - i, j)
            if target <= 0:
                result.append([i, j])
                break
    return result


if __name__ == "__main__":
    with open(sys.argv[1], "w") as f:
        json.dump(generate(321), f)
        f.write("\n")
