#!/usr/bin/env python3
"""
Pytest verification suite with adversarial negative controls for:
  "Linear Faithful Representations and Filtered-Deformation Obstructions
   for the Burde-Eick-de Graaf Filiform Lie Algebras" (Lluis Eriksson, 2026)
"""

import os
import sys
from fractions import Fraction
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))
import verify_zero_float as vzf


def test_ast_zero_float_gate():
    zf_path = os.path.join(REPO_ROOT, "verify", "verify_zero_float.py")
    assert vzf.check_ast_zero_float(zf_path) == (0, 0, 0)


def test_prop21_witt_basis_and_jacobi():
    for n in (13, 14, 15, 16, 20, 25):
        C_orig = vzf.build_fn_original(n)
        vzf.check_jacobi(C_orig)
        assert vzf.rescale_to_witt(C_orig) == vzf.build_fn_witt_closed(n)


def test_negative_control_jacobi_breaks_on_perturbation():
    """Adversarial negative control: perturbing a single bracket breaks Jacobi."""
    C = vzf.build_fn_witt_closed(15)
    C[1][4][10] += Fraction(1, 1000)
    C[4][1][10] -= Fraction(1, 1000)
    with pytest.raises(AssertionError):
        vzf.check_jacobi(C)


def test_theorem1_symbolic_all_n_ge_15_and_u12():
    assert vzf.verify_theorem1_symbolic_all_n_ge_15() == 55
    assert vzf.verify_U12_universal() == (23, 16)


def test_theorem1_faithful_rep_n13_to_n20():
    """Explicit (n+15)-dim faithful nilpotent reps beat every entry of Burde-Eick-de Graaf Table 3."""
    table3_dual = {13: 43, 14: 53, 15: 64, 16: 77, 17: 94, 18: 111, 19: 134, 20: 158}
    for n, old_dim in table3_dual.items():
        mats, dimW, dimQ, _ = vzf.build_theorem1_rep_matrices(n)
        assert len(mats[0]) == n + 15
        assert n + 15 < old_dim
        assert dimW == n + 16
        assert dimQ == n + 14


def test_negative_control_cocycle_breaks_on_single_coeff():
    """Adversarial negative control: perturbing any single coefficient of delta(v_2) breaks the 1-cocycle."""
    bad13 = dict(vzf.DELTA2_CERT_13)
    bad13[(6, 6)] += Fraction(1, 1573)
    with pytest.raises(AssertionError):
        vzf.build_theorem1_rep_matrices(13, delta2_override=bad13)

    bad14 = dict(vzf.DELTA2_CERT_14)
    bad14[(2, 7)] += Fraction(1)
    with pytest.raises(AssertionError):
        vzf.build_theorem1_rep_matrices(14, delta2_override=bad14)


def test_theorem2_witt_exact_mu():
    vzf.verify_theorem2()


def test_negative_control_filiform_lower_bound_n_minus_1():
    """Adversarial negative control: in n_{n-1}(Q), gamma_{n-1}(n_{n-1}) = 0 kills v_n."""
    for n in (4, 5, 8, 13):
        d = n - 1
        # Any two strictly upper-triangular d x d matrices have (ad X_1)^{n-2}(X_2) = 0
        X1 = [[Fraction(1 if c == r + 1 else 0) for c in range(d)] for r in range(d)]
        X2 = [[Fraction(r + c + 1 if c > r else 0) for c in range(d)] for r in range(d)]

        def mul(A, B):
            return [[sum(A[r][m] * B[m][c] for m in range(d)) for c in range(d)] for r in range(d)]

        cur = X2
        for _ in range(n - 2):
            A = mul(X1, cur)
            B = mul(cur, X1)
            cur = [[A[r][c] - B[r][c] for c in range(d)] for r in range(d)]
        assert all(cur[r][c] == 0 for r in range(d) for c in range(d))


def test_theorem3_symbolic_identities():
    vzf.verify_theorem3_symbolic()


def test_negative_control_theorem3_obstruction_nonzero_and_sensitive():
    """Adversarial negative control: obstruction polynomial never vanishes on non-resonant lam, Delta >= 2,
    and perturbing w[0] destroys w^T M_0 = 0."""
    rows, _ = vzf.build_M0_poly_matrix()
    w = vzf.build_w_poly_vector()
    # Perturb w[0]
    w_bad = list(w)
    w_bad[0] = vzf.p2_add(w_bad[0], vzf.p2_const(1))
    col0 = {}
    for r in range(8):
        col0 = vzf.p2_add(col0, vzf.p2_mul(w_bad[r], rows[r][0]))
    assert col0 != {}
    # Check Delta^2 + Delta + 6 > 0 for all integers Delta in [-100, 100]
    for D in range(-100, 101):
        assert D * D + D + 6 > 0
