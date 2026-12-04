# Gauss–Legendre Quadrature

A small Python package for Gauss–Legendre quadrature, with MkDocs documentation (Spanish).

An $n$-point rule integrates polynomials of degree up to $2n-1$ exactly. Its nodes are the roots of the Legendre polynomial $P_n$, and the weights come from the orthogonality of the $P_k$ on $[-1,1]$. An affine change of variables maps any interval $[a,b]$ onto $[-1,1]$.

- Code: [`gauss_quadrature.py`](gauss_quadrature.py)
- Docs: [`docs/`](docs/index.md) (explanation, tutorials, API reference)

```bash
pip install -e .
mkdocs serve
```

*Course project, Computational Physics (FS0432), Universidad de Costa Rica.*
