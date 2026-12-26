"""Illustrate a radial logarithmic twist and a strain-preserving core cutoff."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from scipy.special import expit


def smooth(z):
    v = np.clip(z, 1e-10, 1 - 1e-10)
    return expit(1 / (1 - v) - 1 / v)


s = np.linspace(-12, 0, 120001)
c = 2.0
fig, axes = plt.subplots(1, 3, figsize=(11.1, 4.25), layout="constrained")
for ax, num, label in zip(
    axes, range(3), ["A   Reference disk", "B   Infinite twist", "C   Rounded core"]
):
    ax.set_title(label, loc="left", pad=11, color="#162F4C", weight="bold", fontsize=13)
    d = c * smooth((-s - 0.05) / 0.34)
    if num == 0:
        d *= 0
    if num == 2:
        d *= smooth((s + 1.75) / 0.5)
    p = cumulative_trapezoid(d, s, initial=0)
    ang = p - p[-1]
    for j in range(12):
        w = np.exp(s + 1j * (ang + np.pi * j / 6))[::35]
        ax.plot(
            w.real,
            w.imag,
            color="#C34B22" if j % 3 == 0 else "#056457",
            lw=2 if j % 3 == 0 else 1,
        )
    for r in (0.07, 0.14, 0.25, 0.4, 0.6, 0.8, 1):
        ax.add_patch(
            plt.Circle(
                (0, 0),
                r,
                fill=False,
                color="#162F4C" if r == 1 else "#93ADBA",
                lw=1 if r == 1 else 0.65,
            )
        )
    if num == 2:
        ax.add_patch(
            plt.Circle((0, 0), np.exp(-1.75), color="#F4BF7280", lw=0, zorder=-1)
        )
    ax.set(aspect="equal", xlim=(-1.04, 1.04), ylim=(-1.04, 1.04))
    ax.axis("off")
fig.savefig("twist.png", dpi=160)
