"""Periodic diagnostic for the scale and sign of the phase correction, Sections 13-14."""

import numpy as np
from numpy.fft import fft2, ifft2, fftfreq
from scipy.special import jv


def run(n, d):
    x, y = np.meshgrid(
        2 * np.pi * np.arange(n) / n, 2 * np.pi * np.arange(n) / n, indexing="ij"
    )
    k, ky = np.meshgrid(fftfreq(n, 1 / n), fftfreq(n, 1 / n), indexing="ij")

    def mult(h, g):
        return ifft2(h * fft2(g)).real

    def D(i, g):
        return mult(1j * (k if i == 0 else ky), g)

    # Radial disk kernel proportional to (1-|x|^2)^3 at radius one.
    r = np.hypot(k, ky)
    v = np.where(r > 0, r, 1)
    w = np.where(r > 0, 384 * jv(4, v) / v**4, 1.0)
    mass = 1 / 20
    W = np.where(r > 0, (1 - w) * w / (mass * v * v), 1.0)
    f = d * np.sin(y)
    h = d * np.sin(x + f + y) / 2
    f = f - h
    q = mult(w, f)
    p = mult(w, h)
    u = q - f
    z = p - h
    a, b, c, e = (
        1 + D(0, (f + q) / 2),
        D(1, (f + q) / 2),
        D(0, (h + p) / 2),
        1 + D(1, (h + p) / 2),
    )
    Y = [mult(w, e * u - b * z), mult(w, -c * u + a * z)]
    # For [[a,b],[c,e]], cofactor transpose = [[e,-b],[-c,a]].
    A = 1 + mult(W, D(0, f) + D(1, h)) / 2 + 1j * mult(W, D(0, h) - D(1, f)) / 2
    angle = np.angle(A)
    Z = [-2 * mass * D(1, angle), 2 * mass * D(0, angle)]

    def mag(v):
        return max(np.max(abs(D(j, t))) for t in v for j in (0, 1))

    dy = D(0, Y[0]) + D(1, Y[1])
    det = (1 + D(0, q)) * (1 + D(1, p)) - D(1, q) * D(0, p)
    err = max(np.max(abs(dy - mult(w, det - 1))), np.max(abs(D(0, Z[0]) + D(1, Z[1]))))
    good = mag([Y[j] - Z[j] for j in (0, 1)])
    bad = mag([Y[j] + Z[j] for j in (0, 1)])
    return err, mag(Y) / d, good / d**2, bad / d


if __name__ == "__main__":
    for n in (64, 128):
        for i in (3, 5, 7, 9):
            d = 2.0**-i
            r = run(n, d)
            print(n, d, *[f"{x:.8g}" for x in r])
            assert r[0] < 1e-11 and 0 < r[2] < 1 and r[3] > r[1]
