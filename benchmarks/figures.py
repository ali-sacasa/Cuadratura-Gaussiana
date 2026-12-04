"""Generate the figures in ../assets.

    python benchmarks/figures.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from orthogonal_quadrature import gauss_rule  # noqa: E402

ASSETS = ROOT / "assets"
ASSETS.mkdir(exist_ok=True)


def trapezoid(f, n):
    x = np.linspace(-1, 1, n)
    y = f(x)
    h = x[1] - x[0]
    return h * (y.sum() - 0.5 * (y[0] + y[-1]))


def simpson(f, n):
    n = n if n % 2 else n + 1  # odd number of points
    x = np.linspace(-1, 1, n)
    y = f(x)
    h = x[1] - x[0]
    return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


def gauss(f, n):
    x, w = gauss_rule("legendre", n)
    return w @ f(x)


def convergence_figure():
    # (integrand, exact value of its integral over [-1, 1])
    integrands = {
        r"$e^x$ (entire)": (lambda x: np.exp(x), np.e - 1 / np.e),
        r"$1/(1+25x^2)$ (poles at $\pm i/5$)": (lambda x: 1 / (1 + 25 * x**2), 0.4 * np.arctan(5)),
        r"$|x - 1/\pi|^3$ ($C^2$, not $C^3$)": (
            lambda x: np.abs(x - 1 / np.pi) ** 3,
            ((1 + 1 / np.pi) ** 4 + (1 - 1 / np.pi) ** 4) / 4,
        ),
    }
    ns = np.unique(np.round(np.geomspace(3, 200, 30)).astype(int))
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    for ax, (label, (f, exact)) in zip(axes, integrands.items()):
        for name, rule in (("trapezoid", trapezoid), ("Simpson", simpson), ("Gauss–Legendre", gauss)):
            err = [max(abs(rule(f, n) - exact), 1e-17) for n in ns]
            ax.loglog(ns, err, marker="o", ms=2.5, label=name)
        ax.set_title(label)
        ax.set_xlabel("function evaluations $n$")
        ax.grid(True, which="both", alpha=0.3)
    axes[0].set_ylabel("absolute error")
    axes[0].legend(frameon=False)
    fig.suptitle("Convergence is governed by the regularity of the integrand", y=1.02)
    fig.tight_layout()
    fig.savefig(ASSETS / "convergence.png", dpi=160, bbox_inches="tight")


def interlacing_figure():
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for n in range(1, 21):
        x, w = gauss_rule("legendre", n)
        ax.scatter(x, np.full_like(x, n), s=90 * w, color="C3", alpha=0.8)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$n$ (size of the truncation $J_n$)")
    ax.set_title("Spectra of $J_1 \\subset J_2 \\subset \\dots$: Gauss–Legendre nodes interlace\n(marker area $\\propto$ weight)")
    ax.set_yticks(range(1, 21, 2))
    ax.invert_yaxis()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(ASSETS / "interlacing.png", dpi=160)


def semicircle_figure():
    n = 40
    x, w = gauss_rule("chebyshev2", n)
    # density estimate: weight divided by the local node spacing
    edges = np.concatenate(([-1.0], (x[1:] + x[:-1]) / 2, [1.0]))
    density = w / np.diff(edges)
    t = np.linspace(-1, 1, 400)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(t, np.sqrt(1 - t**2), color="k", lw=1.2, label=r"$\sqrt{1-x^2}$ (semicircle)")
    ax.bar(x, density, width=np.diff(edges), alpha=0.35, color="C0", edgecolor="C0",
           label=f"spectral measure of $J_{{{n}}}$ at $e_0$, $w_j / \\Delta x_j$")
    ax.set_xlabel("$x$")
    ax.set_title("The free Jacobi operator: constant coefficients, semicircular spectral measure")
    ax.legend(frameon=False, loc="lower center")
    fig.tight_layout()
    fig.savefig(ASSETS / "semicircle.png", dpi=160)


if __name__ == "__main__":
    convergence_figure()
    interlacing_figure()
    semicircle_figure()
    print("figures written to", ASSETS)
