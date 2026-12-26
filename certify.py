"""Verified constants for the no-crossing construction at a selected cutoff."""

import json
from pathlib import Path
from math import comb
from flint import arb as R, ctx

ctx.prec = 160
pi = R.pi()


def sinc(x):
    if x.is_zero():
        return R(1)
    return x.sin() / x


def balance(eta, w, a):
    # First four terms of sqrt(1-y) on y <= eta^2. The full quarter
    # integrand multiplying the root is bounded by 1+eta in modulus.
    result = R(0)
    for j, coeff in enumerate([R(1), -R(1) / 2, -R(1) / 8, -R(1) / 16]):
        term = R(0)
        for l in range(2 * j + 1):
            n = j - l
            u = 4 * n * pi * w
            v = w * ((sinc(a + u) + sinc(a - u)) / 2 + eta * sinc(u))
            if n == 0:
                v -= eta / 4
            term += comb(2 * j, l) * v
        result += coeff * eta ** (2 * j) * term / (4**j)
    tail = (1 + eta) * eta**8 / (4 * (1 - eta**2))
    return result + R(0, tail.abs_upper())


def verify(d):
    eta = R(1) / 100
    b = eta**2 / 2
    a = pi / 2 + eta.asin()
    alpha = pi / 2 + b.asin()
    lo, hi = map(R, d["width"])
    assert eta / 4 < lo < hi < eta / 2 and hi - lo < R("1e-11")
    assert balance(eta, lo, a) < 0 < balance(eta, hi, a)
    Kp = 8 * ((1 - b * b).sqrt() + b * alpha) / b
    Kq = 2 * pi * eta / (1 - eta**2).sqrt() + a / lo
    assert Kp < R(d["p_cap"]) <= 170000
    assert Kq < R(d["q_cap"]) <= 700
    assert R(d["gap"]) < R("0.30")
    h0 = R(1) / 2 - R("0.29") * eta
    assert (pi * h0).sin() / pi > R(d["gap"]) > R("0.29")
    assert R("0.99") * R("0.29") * eta**2 > b / 2
    assert R("0.60") < a.sin() / a - eta**2 < a.sin() / a + eta**2 < R("0.65")
    assert eta + b < eta * R(2).sqrt() < R(d["m_cap"]) < R("0.015")
    return Kp, Kq, R(2).sqrt() * eta


if __name__ == "__main__":
    data = json.loads(Path("bench.json").read_text())
    for k, z in zip(
        ("p angular speed", "q angular speed bound", "dot product bound"), verify(data)
    ):
        print(k, z.str(14))
    bad = [
        ("width", ["0.003", "0.003000000001"]),
        ("width", ["0.004", "0.004000000001"]),
        ("p_cap", "159900"),
        ("q_cap", "320"),
        ("gap", "0.28"),
        ("m_cap", "0.013"),
    ]
    for key, value in bad:
        try:
            verify({**data, key: value})
        except AssertionError:
            pass
        else:
            raise ValueError("failed to reject altered record")
    print(len(bad), "altered intervals and bounds rejected")
