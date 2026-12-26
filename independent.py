"""Independent direct quadrature of the traveling waves and their chords."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

eta = 0.01
b = eta * eta / 2
alpha = np.arccos(-eta)
a = np.arccos(-b)
K = 4 * (np.sin(a) + a * b) / b
nodes, weights = leggauss(48)


def theta(t, angle, w):
    s = t - 0.5 * np.floor(2 * t + 0.5)
    sign = np.where(np.cos(2 * np.pi * t) >= 0, 1, -1)
    return sign * angle * np.clip(s / w, -1, 1)


def p(t):
    th = theta(2 * t, a, a / K)
    return np.array([np.sin(th), np.zeros_like(t), np.cos(th)])


def q(t, w):
    x = eta * np.cos(2 * np.pi * t)
    r = np.sqrt(1 - x * x)
    th = theta(t, alpha, w)
    return np.array([x, r * np.sin(th), -r * np.cos(th)])


def chord(pwave, center, h, w):
    if pwave:
        half = 0.25
        width = a / (2 * K)
    else:
        half = 0.5
        width = w
    lo = center - h / 2
    hi = center + h / 2
    cuts = [
        j * half + offset
        for j in range(-8, 9)
        for offset in (-width, width)
        if lo < j * half + offset < hi
    ]
    cuts = [lo] + cuts + [hi]
    total = np.zeros(3)
    for u, v in zip(cuts, cuts[1:]):
        t = (u + v) / 2 + (v - u) * nodes / 2
        data = p(t) if pwave else q(t, w)
        total += (v - u) * (data @ weights) / 2
    return total


def root():
    return brentq(lambda w: chord(False, 0.0, 1.0, w)[2], eta / 4, eta / 2, xtol=1e-16)


if __name__ == "__main__":
    w = root()
    assert 0.00389077926082 < w < 0.00389077926084
    print("independent width %.15f" % w)
    for i in [True, False]:
        mean = chord(i, 0.0, 1.0, w)
        print("mean norm for", ("p" if i else "q"), "%.2e" % np.linalg.norm(mean))
        assert np.linalg.norm(mean) < 1e-13
    print("h         active component    separation from p support")
    for h in [1e-6, 0.002, 2 * w, 0.1, 0.25, 0.49, 0.497, 0.4971, 0.498, 0.5]:
        v = chord(False, 0.0, h, w)
        assert abs(v[1]) < 1e-13
        z = -b * h - v[2]
        x = abs(v[0]) - (0.5 - h)
        assert max(x, z) > 0
        print(
            "%.9f     %s              %.10e" % (h, ("X" if x > z else "Z"), max(x, z))
        )
    rng = np.random.default_rng(1907)
    for h in rng.uniform(0.01, 0.5, 75):
        u, v = rng.uniform(0, 1, 2)
        assert abs(chord(True, u, h, w)[0]) <= 0.5 - h + 1e-12
        assert np.sign(chord(False, v, h, w)[1]) == np.sign(np.sin(2 * np.pi * v))
    print("75 phase checks passed")
