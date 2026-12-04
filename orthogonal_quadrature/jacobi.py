r"""Gaussian quadrature as spectral theory of Jacobi operators.

A positive Borel measure :math:`\mu` on :math:`\mathbb{R}` with finite moments
determines monic orthogonal polynomials that satisfy a three-term recurrence

.. math::

    p_{k+1}(x) = (x - \alpha_k)\, p_k(x) - \beta_k\, p_{k-1}(x),

and the recurrence coefficients assemble into the **Jacobi operator**

.. math::

    J = \begin{pmatrix}
        \alpha_0 & \sqrt{\beta_1} & & \\
        \sqrt{\beta_1} & \alpha_1 & \sqrt{\beta_2} & \\
        & \sqrt{\beta_2} & \alpha_2 & \ddots \\
        & & \ddots & \ddots
    \end{pmatrix}

on :math:`\ell^2(\mathbb{N})`. When the moment problem is determinate, :math:`\mu`
is (up to the factor :math:`\mu(\mathbb{R})`) the spectral measure of :math:`J`
at the vector :math:`e_0`. This is the spectral-theorem form of Favard's theorem.

**Golub–Welsch.** Truncate :math:`J` to its top-left :math:`n \times n` block
:math:`J_n`. The *n*-point Gauss rule for :math:`\mu` is the spectral measure
of :math:`J_n` at :math:`e_0`:

* nodes :math:`x_j` = eigenvalues of :math:`J_n` = zeros of :math:`p_n`;
* weights :math:`w_j = \mu(\mathbb{R})\, |v_j(0)|^2`, where :math:`v_j` is the
  normalised eigenvector of :math:`x_j`.

It is exact for polynomials of degree :math:`\le 2n-1`, because
:math:`\langle e_0, x^k e_0 \rangle` computed with :math:`J_n` agrees with the
one computed with :math:`J` for :math:`k \le 2n-1`: a walk of length
:math:`k` from :math:`e_0` cannot reach row :math:`n`.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import gamma, pi, sqrt
from typing import Callable

import numpy as np
from scipy.linalg import eigh_tridiagonal


@dataclass(frozen=True)
class Family:
    """A measure described by its total mass and its recurrence coefficients."""

    name: str
    weight: str
    support: tuple[float, float]
    mass: float
    alpha: Callable[[int], float]
    beta: Callable[[int], float]  # beta(k) for k >= 1


FAMILIES: dict[str, Family] = {
    "legendre": Family(
        "Legendre", "1", (-1.0, 1.0), 2.0,
        alpha=lambda k: 0.0,
        beta=lambda k: k * k / (4.0 * k * k - 1.0),
    ),
    "chebyshev1": Family(
        "Chebyshev (1st kind)", "(1 - x^2)^(-1/2)", (-1.0, 1.0), pi,
        alpha=lambda k: 0.0,
        beta=lambda k: 0.5 if k == 1 else 0.25,
    ),
    "chebyshev2": Family(
        "Chebyshev (2nd kind) / semicircle", "(1 - x^2)^(1/2)", (-1.0, 1.0), pi / 2,
        alpha=lambda k: 0.0,
        beta=lambda k: 0.25,
    ),
    "hermite": Family(
        "Hermite", "exp(-x^2)", (-np.inf, np.inf), sqrt(pi),
        alpha=lambda k: 0.0,
        beta=lambda k: k / 2.0,
    ),
    "laguerre": Family(
        "Laguerre", "exp(-x)", (0.0, np.inf), 1.0,
        alpha=lambda k: 2.0 * k + 1.0,
        beta=lambda k: float(k * k),
    ),
}


def jacobi_matrix(family: str | Family, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Diagonal and off-diagonal of the truncated Jacobi matrix :math:`J_n`."""
    fam = FAMILIES[family] if isinstance(family, str) else family
    diag = np.array([fam.alpha(k) for k in range(n)], dtype=float)
    off = np.sqrt(np.array([fam.beta(k) for k in range(1, n)], dtype=float))
    return diag, off


def golub_welsch(diag: np.ndarray, off: np.ndarray, mass: float) -> tuple[np.ndarray, np.ndarray]:
    """Nodes and weights of the Gauss rule whose Jacobi matrix is given.

    The nodes are the spectrum of :math:`J_n` and the weights are the spectral
    measure at :math:`e_0`. Uses a symmetric tridiagonal eigensolver, O(n^2).
    """
    nodes, vecs = eigh_tridiagonal(diag, off)
    weights = mass * vecs[0, :] ** 2
    return nodes, weights


def gauss_rule(family: str, n: int) -> tuple[np.ndarray, np.ndarray]:
    """The n-point Gauss rule for one of the classical measures in :data:`FAMILIES`."""
    diag, off = jacobi_matrix(family, n)
    return golub_welsch(diag, off, FAMILIES[family].mass)


def lanczos(x: np.ndarray, w: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray, float]:
    r"""Jacobi matrix of an arbitrary discrete measure :math:`\sum_i w_i \delta_{x_i}`.

    Runs the Lanczos iteration on :math:`\operatorname{diag}(x)` with starting
    vector :math:`\sqrt{w}/\|\sqrt{w}\|`, with full reorthogonalisation. The
    Krylov basis it builds is the orthonormal polynomial basis of
    :math:`L^2(\mu)`. This is the Stieltjes procedure, written as linear algebra.

    Discretise any measure finely enough (for example with a high-order Gauss
    rule) and this returns its recurrence coefficients, hence its Gauss rules.
    """
    x = np.asarray(x, dtype=float)
    w = np.asarray(w, dtype=float)
    if np.any(w < 0):
        raise ValueError("weights of a positive measure must be non-negative")
    mass = float(w.sum())
    q = np.sqrt(w) / sqrt(mass)
    Q = np.zeros((x.size, n))
    diag, off = np.zeros(n), np.zeros(max(n - 1, 0))
    prev, b_prev = np.zeros_like(q), 0.0
    for k in range(n):
        Q[:, k] = q
        v = x * q
        diag[k] = q @ v
        v = v - diag[k] * q - b_prev * prev
        v -= Q[:, : k + 1] @ (Q[:, : k + 1].T @ v)  # full reorthogonalisation
        if k < n - 1:
            b = np.linalg.norm(v)
            if b == 0:
                raise ValueError(f"the measure has only {k + 1} support points")
            off[k] = b
            prev, q, b_prev = q, v / b, b
    return diag, off, mass


def moment(family: str, k: int) -> float:
    r"""Exact moment :math:`\int x^k \, d\mu` of a classical measure (for testing)."""
    if family == "laguerre":
        return float(gamma(k + 1))
    if k % 2:
        return 0.0
    m = k // 2
    if family == "legendre":
        return 2.0 / (k + 1)
    if family == "chebyshev1":
        return pi * gamma(2 * m + 1) / (4 ** m * gamma(m + 1) ** 2)
    if family == "chebyshev2":  # (pi/2) * Catalan(m) / 4^m
        return (pi / 2) * gamma(2 * m + 1) / (gamma(m + 1) * gamma(m + 2)) / 4 ** m
    if family == "hermite":
        return gamma(m + 0.5)
    raise KeyError(family)
