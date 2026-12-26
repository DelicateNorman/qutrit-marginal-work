"""Floating-point experiment at larger sizes. No truncation or roundoff certificates."""

import numpy as np
from scipy.special import gammaln

beta = 1.4915470637066847
phi = (1 + np.sqrt(5)) / 2
energies = np.array([0.0, 1.0, phi])
p = np.exp(-beta * energies)
p /= p.sum()
mean = p @ energies
V = p @ (energies - mean) ** 2
k3 = p @ (energies - mean) ** 3
k4 = p @ (energies - mean) ** 4 - 3 * V**2
tau = p.prod() / V


def compare(n, f, g):
    d = np.log(beta * np.sqrt(2 * np.pi * n * V)) / beta
    j0 = round(n * p[2])
    width = round(8 * np.sqrt(n))
    j = np.arange(max(0, j0 - width), min(n, j0 + width) + 1)[:, None]
    i = np.floor(n * mean + d - phi * j) + np.arange(-48, 6)
    j = np.broadcast_to(j, i.shape)
    mask = (i >= 0) & (i + j <= n)
    i, j = i[mask], j[mask]
    energies = i + phi * j - n * mean
    logmass = (
        gammaln(n + 1)
        - n * np.log(2)
        - gammaln(i + 1)
        - gammaln(j + 1)
        - gammaln(n - i - j + 1)
    )
    order = np.argsort(energies)
    mass = np.exp(logmass[order])
    energy = energies[order]
    end = np.searchsorted(np.cumsum(mass), 1)
    cutoff = energy[end]
    loss = cutoff - mass[:end] @ (cutoff - energy[:end])
    u = (cutoff - d) * np.sqrt(n)
    a = d - 2 / beta
    A = (
        -1 / (beta**2 * V)
        + k4 / (8 * V**2)
        - 0.5 * (a * a / V + a * k3 / V**2 + 15 * k3**2 / (36 * V**3))
    )
    measured = n * (loss - d + 1 / beta) + A / beta
    lam = n / f**2
    b = np.arange(-20, 6500)[:, None]
    a = np.round(b / phi) + np.arange(-18, 19)
    q = (a + phi * b) / np.sqrt(lam)
    r = np.sqrt(lam / 5) * (a - b / phi)
    mask = (q > 0) & (abs(r) < 9)
    t = n * p[1] + d
    t1 = (t * f + n * p[2] * g) % 1
    t2 = (t * g + n * p[2] * (f + g)) % 1
    phase = (a * t1 + b * t2 + q * u)[mask]
    coeff = (
        beta
        * np.exp(-2 * np.pi**2 * tau * r[mask] ** 2)
        / (2 * np.pi**2 * q[mask] ** 2)
    )
    predicted = coeff @ np.cos(2 * np.pi * phase) - beta * u * u / 2
    print(
        "%6d  %8.4f %8.4f %8.4f %8.4f"
        % (n, u, measured, predicted, measured - predicted)
    )


if __name__ == "__main__":
    print("n, scaled cutoff, measured, predicted at cutoff, difference")
    for f, g in [(13, 21), (34, 55), (89, 144), (144, 233), (233, 377)]:
        compare(9 * f * f, f, g)
        compare(9 * f * f + 1, f, g)
