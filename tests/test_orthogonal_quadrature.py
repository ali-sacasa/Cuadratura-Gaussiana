import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import roots_hermite, roots_laguerre, roots_legendre

from orthogonal_quadrature import FAMILIES, gauss_rule, golub_welsch, jacobi_matrix, lanczos, moment


@pytest.mark.parametrize("family", sorted(FAMILIES))
@pytest.mark.parametrize("n", [1, 2, 5, 12])
def test_exact_up_to_degree_2n_minus_1(family, n):
    x, w = gauss_rule(family, n)
    for k in range(2 * n):
        exact = moment(family, k)
        scale = w @ np.abs(x) ** k  # odd moments cancel; compare against the size of the terms
        assert abs(w @ x**k - exact) <= 1e-11 * max(scale, 1.0), (family, n, k)


@pytest.mark.parametrize("family", sorted(FAMILIES))
def test_not_exact_at_degree_2n(family):
    n = 4
    x, w = gauss_rule(family, n)
    assert not np.isclose(w @ x ** (2 * n), moment(family, 2 * n), rtol=1e-6)


@pytest.mark.parametrize(
    "family, reference",
    [("legendre", roots_legendre), ("hermite", roots_hermite), ("laguerre", roots_laguerre)],
)
def test_matches_reference_implementations(family, reference):
    for n in (3, 10, 40):
        x, w = gauss_rule(family, n)
        xr, wr = reference(n)
        assert np.allclose(x, xr) and np.allclose(w, wr)


def test_chebyshev_first_kind_closed_form():
    n = 9
    x, w = gauss_rule("chebyshev1", n)
    expected = np.sort(np.cos((2 * np.arange(1, n + 1) - 1) * np.pi / (2 * n)))
    assert np.allclose(x, expected)
    assert np.allclose(w, np.pi / n)


def test_weights_positive_and_sum_to_mass():
    for family, fam in FAMILIES.items():
        x, w = gauss_rule(family, 15)
        assert np.all(w > 0)
        assert np.isclose(w.sum(), fam.mass)
        lo, hi = fam.support
        assert np.all((x > lo) & (x < hi))


def test_nodes_interlace():
    # Cauchy interlacing for the nested principal submatrices J_n ⊂ J_{n+1}
    for n in range(1, 20):
        a, _ = gauss_rule("legendre", n)
        b, _ = gauss_rule("legendre", n + 1)
        assert np.all(b[:-1] < a) and np.all(a < b[1:])


def test_lanczos_recovers_legendre_recurrence():
    xs, ws = roots_legendre(400)          # fine discretisation of Lebesgue measure on [-1, 1]
    diag, off, mass = lanczos(xs, ws, 10)
    d_ref, o_ref = jacobi_matrix("legendre", 10)
    assert np.isclose(mass, 2.0)
    assert np.allclose(diag, d_ref, atol=1e-12)
    assert np.allclose(off, o_ref, atol=1e-12)


def test_gauss_rule_for_a_nonclassical_measure():
    # d mu = e^x dx on [-1, 1]: no closed-form recurrence, so build it with Lanczos
    xs, ws = roots_legendre(400)
    diag, off, mass = lanczos(xs, ws * np.exp(xs), 6)
    x, w = golub_welsch(diag, off, mass)
    for k in range(12):
        exact, _ = quad(lambda t: t**k * np.exp(t), -1, 1)
        assert np.isclose(w @ x**k, exact, rtol=1e-10, atol=1e-13)


def test_spectral_convergence_for_analytic_integrands():
    exact = np.exp(1) - np.exp(-1)
    errs = []
    for n in (2, 4, 8):
        x, w = gauss_rule("legendre", n)
        errs.append(abs(w @ np.exp(x) - exact))
    # super-algebraic decay: each doubling of n squares (roughly) the error
    assert errs[1] < errs[0] ** 2 * 10 and errs[2] < 1e-14
