# Linear Faithful Representations and Filtered-Deformation Obstructions for the Burde-Eick-de Graaf Filiform Lie Algebras

Author: Lluis Eriksson (2026)
License: MIT

## Overview

This repository contains the paper (`paper/main.tex`, `paper/main.pdf`), exact rational verification (`verify/verify_zero_float.py`), 50-digit numerical cross-checks (`verify/hp_check.py`), TeX parity gate (`verify/check_tex_parity.py`), adversarial pytest suite (`tests/test_all.py`), and pure `Init`-only Lean 4.36.0 formalization (`lean/FiliformMu.lean`, `lean/AuditAxioms.lean`) establishing:

1. **Proposition 2.1 (Witt-Basis Presentation):** Under $v_1 = e_1$, $v_k = \frac{1}{6(k-2)!} e_k$ ($2 \le k \le n$), the Burde-Eick-de Graaf filiform Lie algebra $\mathfrak{f}_n$ ($n \ge 13$, over any field $K$ of characteristic $0$) is an explicit weight-shift $\Delta = n - 11$ deformation of the truncated positive Witt algebra $\mathfrak{w}_n = L_1 / L_{n+1}$ perturbing only the $14$ brackets $2 \le i < j$, $7 \le i + j \le 11$ (plus three shift-$2\Delta$ brackets at $n = 13$).
2. **Theorem 1 (Sharp Linear Upper Bound):** $n \le \mu(\mathfrak{f}_n) \le n + 15$ for every $n \ge 13$ and every field $K$ of characteristic $0$, settling the polynomial-growth conjecture of Burde, Eick, and de Graaf (*J. Algebra* 322 (2009), 602-612) in sharp linear order and improving every entry of their Table 3 ($43..158 \to 28..35$ for $13 \le n \le 20$) and the sub-exponential bound of Burde and Moens (*J. Algebra* 325 (2011), 440-460).
3. **Theorem 2 (Exact Witt Contrast):** $\mu(\mathfrak{w}_n) = n$ for every $n \ge 3$ and every field $K$ of characteristic $0$.
4. **Theorem 3 (All-Orders Filtered-Deformation Obstruction):** For every $n \ge 13$, every field $K$ of characteristic $0$, and every non-resonant $\lambda \in K \setminus \{0, -1, \dots, -(n - 1)\}$, $\mathfrak{f}_n$ admits no $(n + 1)$-dimensional filtered representation $\rho : \mathfrak{f}_n \to \mathfrak{n}_{n+1}(K)$ with leading homogeneous part $V_{\lambda, 0}$.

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

- **Lean 4.36.0 (`lean/FiliformMu.lean`, pure `Init`-only, `warningAsError = true`, standard axioms $\subseteq \{\text{propext}, \text{Quot.sound}\}$):** Formalizes the Pascal recurrence identity (Prop. 2.1), bulk and boundary Witt-rail 1-cocycle identities (Lemma 3.1), $v_2 \cdot (v_8 \cdot u_{12}) = -224(v_1^*)^2$ (Lemma 3.2), positivity of $P(n)$, all 55 cleared-denominator $\mathbb{Z}[n]$ cocycle equations and $\eta_n(v_{11}) = 0$ for $n \ge 15$ (Prop. 3.3), all 3 commutator identities of Theorem 2, and all bivariate $\mathbb{Z}[\lambda, s]$ identities of Theorem 3 ($w^T M_0 = 0$, $w^T b_0$, $s^2 + s + 6 > 0$, $M_0 v_{\text{gauge}} = 0$, $(2 M_0^{(7,0)})\operatorname{adj} = (128\det M_0^{(7,0)})I_7$, and exact $\det M_0^{(7,0)}$ factorization).
- **Exact Zero-Float Python (`verify/verify_zero_float.py`, AST `(0, 0, 0)`):** Verifies Jacobi & Witt equivalence ($13 \le n \le 25$), exact $(n+15)\times(n+15)$ faithful representations $\bar{\Phi}_n$ ($13 \le n \le 25$, including $n = 13, 14$), exact $\dim U_{12} = 23$ and quotient dim $16$, $\mu(\mathfrak{w}_n) = n$ ($3 \le n \le 25$), and all symbolic identities.
- **High-Precision Cross-Check (`verify/hp_check.py`, 50-digit `mpmath`):** Cross-checks commutator residuals ($13 \le n \le 20$ for $\mathfrak{f}_n$, $3 \le n \le 20$ for $\mathfrak{w}_n$) and Theorem 3 identities at 50 decimal digits.
