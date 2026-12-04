# Gaussian Quadrature as Spectral Theory

**Sebastián Alí Sacasa Céspedes** — Universidad de Costa Rica

The *n*-point Gauss rule for a measure $\mu$ is the **spectral measure of an $n \times n$ Jacobi matrix**. Its nodes are the eigenvalues, and its weights are the squared first components of the eigenvectors. This repository builds Gaussian quadrature from that operator-theoretic point of view. It contains a tested Python package (Golub–Welsch for the classical families, Lanczos for any measure), a convergence study, and the original Gauss–Legendre course project with its MkDocs documentation (Spanish).

<p align="center"><img src="assets/semicircle.png" width="620" alt="The Gauss rule of the free Jacobi operator approximates the semicircle law"></p>

---

## 1. From a measure to an operator

A positive measure $\mu$ on $\mathbb{R}$ with finite moments has monic orthogonal polynomials, and they satisfy a three-term recurrence

$$
p_{k+1}(x) = (x - \alpha_k)p_k(x) - \beta_k p_{k-1}(x), \qquad \beta_k > 0 .
$$

Multiplication by $x$ on $L^2(\mu)$, written in the orthonormal polynomial basis, becomes the **Jacobi operator** on $\ell^2(\mathbb{N})$:

$$
J = \begin{pmatrix} \alpha_0 & \sqrt{\beta_1} & & \\ \sqrt{\beta_1} & \alpha_1 & \sqrt{\beta_2} & \\ & \sqrt{\beta_2} & \alpha_2 & \ddots \\ & & \ddots & \ddots \end{pmatrix}.
$$

When the moment problem is determinate (for instance, when $\mu$ has compact support), $\mu / \mu(\mathbb{R})$ is the spectral measure of $J$ at $e_0$. Conversely, every such $J$ arises from a measure. This is **Favard's theorem**, which is the spectral theorem in the language of orthogonal polynomials.

## 2. Gauss rules are truncations (Golub–Welsch)

Let $J_n$ be the top-left $n \times n$ block of $J$, with spectral decomposition $J_n v_j = x_j v_j$. Then

$$
\int f \ d\mu \approx \sum_{j=1}^{n} w_j f(x_j), \qquad w_j = \mu(\mathbb{R}) \ \lvert v_j(0) \rvert^2 ,
$$

is exact for every polynomial of degree $\le 2n - 1$. The proof is a path count: $\langle e_0, J^k e_0 \rangle$ is a sum over walks of length $k$ that start and end at $e_0$. A walk that reaches row $n$ needs length at least $2n$, so $J$ and $J_n$ have the same moments up to order $2n-1$.

Two more consequences:

- **Interlacing.** $J_n$ is a principal submatrix of $J_{n+1}$, so Cauchy interlacing makes the zeros of consecutive orthogonal polynomials interlace.
- **Positivity.** The weights are squares, so they are positive. This makes Gauss rules stable, unlike high-order Newton–Cotes rules.

<p align="center"><img src="assets/interlacing.png" width="560" alt="Gauss–Legendre nodes for n = 1 to 20, interlacing"></p>

**The free Jacobi operator.** Constant coefficients $\alpha_k = 0$, $\beta_k = 1/4$ give the Chebyshev polynomials of the second kind, and the spectral measure is the **semicircle law** (figure above). In free probability this is the distribution of a semicircular element, the free analogue of a Gaussian. Families of $n$ free semicircular elements generate the free group factors $L(\mathbb{F}_n)$ (Voiculescu).

## 3. Any measure: Lanczos as the Stieltjes procedure

For a measure with no closed-form recurrence, discretise it finely as $\sum_i w_i \delta_{x_i}$ and run **Lanczos** on $\mathrm{diag}(x)$ with starting vector $\sqrt{w}$. The Krylov basis it builds is the orthonormal polynomial basis of $L^2(\mu)$, so the tridiagonal matrix it produces is $J_n$. The tests use this to build Gauss rules for $e^x \ dx$ on $[-1, 1]$ and to recover the Legendre recurrence to $10^{-12}$.

## 4. Convergence depends on regularity

<p align="center"><img src="assets/convergence.png" width="900" alt="Error against number of evaluations for trapezoid, Simpson and Gauss–Legendre"></p>

- **Entire integrand.** Gauss reaches machine precision with about 10 nodes. Trapezoid ($O(n^{-2})$) and Simpson ($O(n^{-4})$) are still far away.
- **Analytic in a Bernstein ellipse.** The error decays geometrically, at a rate set by the distance to the poles $\pm i/5$.
- **Finite smoothness ($C^2$).** The advantage disappears, and all high-order rules are limited by the kink.

## 5. Code

| | |
|---|---|
| `orthogonal_quadrature/` | `jacobi_matrix`, `golub_welsch`, `gauss_rule` for Legendre, Chebyshev (both kinds), Hermite and Laguerre; `lanczos` for arbitrary measures; exact `moment`s |
| `tests/` | 34 tests: exactness up to degree $2n-1$ (and failure at $2n$), agreement with SciPy, closed-form Chebyshev nodes, positivity, interlacing, Lanczos, spectral convergence |
| `benchmarks/figures.py` | Regenerates every figure in `assets/` |
| `gauss_quadrature.py`, `docs/` | Original course project: Gauss–Legendre with Taylor-expanded integrands, MkDocs site (Spanish) |

```bash
pip install -e ".[dev]"
pytest -q
python benchmarks/figures.py
mkdocs serve        # documentation of the original module
```

```python
from orthogonal_quadrature import gauss_rule, lanczos, golub_welsch
x, w = gauss_rule("hermite", 20)       # ∫ f(x) e^{-x²} dx ≈ w @ f(x)
```

## References

- G. H. Golub, J. H. Welsch, *Calculation of Gauss quadrature rules*, Math. Comp. **23** (1969), 221–230.
- W. Gautschi, *Orthogonal Polynomials: Computation and Approximation*, Oxford University Press, 2004.
- B. Simon, *Szegő's Theorem and Its Descendants: Spectral Theory for L² Perturbations of Orthogonal Polynomials*, Princeton University Press, 2011.
- L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM, 2013.
- D. V. Voiculescu, K. J. Dykema, A. Nica, *Free Random Variables*, CRM Monograph Series **1**, AMS, 1992.

*The original Gauss–Legendre module was a course project for Computational Physics (FS0432), UCR.*

---

## License and citation

© 2026 Sebastián Alí Sacasa Céspedes. **Free for research, teaching and personal use. Commercial use requires a licence.**

| What | Licence |
|---|---|
| Source code | [PolyForm Noncommercial 1.0.0](LICENSE) |
| Documentation (`docs/`, `site/`), figures and README | [CC BY-NC-ND 4.0](LICENSE-DOCS) |

You may read, run, share and cite this work for any non-commercial purpose, with attribution. Any commercial use needs a separate licence from the author(s), including use inside a company product or service, paid consulting, or redistribution of the written material. See [COMMERCIAL.md](COMMERCIAL.md); enquiries to sebastian.sacasa@ucr.ac.cr.

To cite it, use GitHub's **"Cite this repository"** button, which reads [`CITATION.cff`](CITATION.cff).
