# Linear Faithful Representations and Filtered-Deformation Obstructions for the Burde-Eick-de Graaf Filiform Lie Algebras

Author: Lluis Eriksson (2026)
License: MIT

## Overview

This repository contains the paper (`paper/main.tex`, `paper/main.pdf`), exact rational verification (`verify/verify_zero_float.py`), 50-digit numerical cross-checks (`verify/hp_check.py`), TeX parity gate (`verify/check_tex_parity.py`), pytest suite with negative controls (`tests/test_all.py`), and pure `Init`-only Lean 4.36.0 formalization (`lean/FiliformMu.lean`, `lean/AuditAxioms.lean`) establishing:

1. **Proposition 2.1 (Witt-Basis Presentation):** Under $v_1 = e_1$, $v_k = \frac{1}{6(k-2)!} e_k$ ($2 \le k \le n$), the Burde-Eick-de Graaf filiform Lie algebra $\mathfrak{f}_n$ ($n \ge 13$, over any field $K$ of characteristic $0$) is an explicit weight-shift $\Delta = n - 11$ deformation of the truncated positive Witt algebra $\mathfrak{w}_n = L_1 / L_{n+1}$ perturbing only the $14$ brackets $2 \le i < j$, $7 \le i + j \le 11$ (plus three shift-$2\Delta$ brackets at $n = 13$).
2. **Theorem 1.1 (Sharp Linear Upper Bound):** $n \le \mu(\mathfrak{f}_n) \le n + 15$ for every $n \ge 13$ and every field $K$ of characteristic $0$, resolving the polynomial upper-growth question of Burde, Eick, and de Graaf (*J. Algebra* 322 (2009), 602-612) in sharp linear asymptotic order $\mu(\mathfrak{f}_n) = n + O(1)$ and improving every entry of their Table 3 ($43..158 \to 28..35$ for $13 \le n \le 20$) and the sub-exponential bound of Burde and Moens (*J. Algebra* 325 (2011), 440-460, Proposition 4.5).
3. **Proposition 1.2 (Explicit One-Parameter Minimal Realization of $\mathfrak{w}_n$):** For every $n \ge 3$, every field $K$ of characteristic $0$, and every $\lambda \in K$, $X_1 = D_1(\lambda)$ and $X_k = S_{k-1} + D_k(\lambda)$ define a faithful nilpotent representation $\mathfrak{w}_n \hookrightarrow \mathfrak{n}_n(K)$, realizing the known minimal dimension $\mu(\mathfrak{w}_n) = n$ (Burde, *Arch. Math.* 70 (1998), Proposition 5(3)).
4. **Theorem 1.3 (All-Orders Filtered-Deformation Obstruction):** For every $n \ge 13$, every field $K$ of characteristic $0$, and every non-resonant $\lambda \in K \setminus \{0, -1, \dots, -(n - 1)\}$, $\mathfrak{f}_n$ admits no $(n + 1)$-dimensional filtered representation $\rho : \mathfrak{f}_n \to \mathfrak{n}_{n+1}(K)$ with leading homogeneous part $V_{\lambda, 0}$.

## Reproducibility

```bash
python3 verify/verify_zero_float.py
python3 verify/hp_check.py
python3 verify/check_tex_parity.py
pytest -W error -v
(cd lean && lake build && lake env lean AuditAxioms.lean)
sha256sum --check SHA256SUMS
```

## Verification Coverage

- **Lean 4.36.0 (`lean/FiliformMu.lean`, pure `Init`-only, `warningAsError = true`, standard axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$, zero `Classical.choice`):** Formalizes 18 audited constituent scalar and encoded polynomial identities: scalar recurrence `pascal_witt_recurrence` (Prop. 2.1), bulk and boundary scalar Witt-rail identities (Lemma 3.1), integer coefficient identity $(-32)\cdot 7 \cdot 1 = -224$ (Lemma 3.2), all 55 cleared-denominator $\mathbb{Z}[n]$ cocycle residuals, terminal action $\eta_n(v_{11}) = 0$, and $P(n) > 0$ (Prop. 3.3), three scalar commutator identities (Prop. 1.2), and encoded bivariate $\mathbb{Z}[\lambda, s]$ identities for Theorem 1.3 ($w^T(2M_0) = 0$, $w^T(2b_0)$, $s^2 + s + 6 > 0$, $(2M_0)v_{\text{gauge}} = 0$, polynomial matrix inverse certificate $(2M_0^{(7,0)}) B = d I_7$, and factorization of $d$).
- **Exact Zero-Float Python (`verify/verify_zero_float.py`, AST `(0, 0, 0)`):** Verifies original brackets, Jacobi identity, and Witt equivalence ($13 \le n \le 25$), unperturbed Witt-rail cocycle ($3 \le n \le 25$), exact $(n+15)\times(n+15)$ faithful representations $\bar{\Phi}_n$ ($13 \le n \le 25$, including $n = 13, 14$), exact $\dim U_{12} = 23$ and quotient dim $16$ mod $R_{10}$, $\mathfrak{w}_n$ reps ($3 \le n \le 25$ at $\lambda \in \{0, 1, -3/5\}$), and symbolic $M_0(\lambda, s)$ construction, kernels, and exact Laplace-expansion $\det M_0^{(7,0)}$.
- **Complementary High-Precision & Parity Checks (`verify/hp_check.py`, `verify/check_tex_parity.py`, `tests/test_all.py`):** Reuse exact constructors from `verify_zero_float.py` to cross-check 50-digit residuals ($13 \le n \le 20$ for $\mathfrak{f}_n$, $3 \le n \le 20$ for $\mathfrak{w}_n$, and 4 test points for Theorem 1.3 including $M_0 v_{\text{gauge}} = 0$), parse and verify all numerical and symbolic formulas in `paper/main.tex`, and run negative-control tests.
