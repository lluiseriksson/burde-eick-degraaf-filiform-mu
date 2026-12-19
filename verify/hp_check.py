#!/usr/bin/env python3
"""
50-digit high-precision mpmath cross-check for:
  "Linear Faithful Representations and Filtered-Deformation Obstructions
   for the Burde-Eick-de Graaf Filiform Lie Algebras" (Lluis Eriksson, 2026)

Cross-checks at 50 decimal digits (mp.dps = 50), reusing exact rational
constructors from verify_zero_float.py:
  1. Matrix Lie homomorphism residuals ||[Phi_bar_n(v_i), Phi_bar_n(v_j)] - Phi_bar_n([v_i, v_j])||_max
     and faithfulness norm ||Phi_bar_n(v_n)||_max >= 1 for all 13 <= n <= 20.
  2. Matrix Lie homomorphism residuals for the faithful n-dim Witt representation
     of w_n for 3 <= n <= 20 at transcendental lambda = pi.
  3. 50-digit numerical evaluation of w(lam, s)^T * M_0(lam, s),
     w(lam, s)^T * b_0(lam), M_0(lam, s) * v_gauge(lam, s), and
     det M_0^{(7,0)}(lam, s) at four test points:
     (pi, e), (sqrt(2), 2), (1.37, 3), and (-pi, 10).
"""

import os
import sys
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_zero_float as vzf


def frac_to_mpf(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def p2_eval_mpf(poly, x, y):
    acc = mp.mpf(0)
    for (i, j), v in poly.items():
        acc += frac_to_mpf(v) * (x ** i) * (y ** j)
    return acc


def main():
    mp.mp.dps = 50
    tol = mp.mpf("1e-35")

    # 1. Cross-check Theorem 1.1 representations for 13 <= n <= 20
    max_rel_err_t1 = mp.mpf(0)
    for n in range(13, 21):
        C = vzf.build_fn_witt_closed(n)
        mats_q, _, _, _ = vzf.build_theorem1_rep_matrices(n, C)
        D = n + 15
        mats = [mp.matrix([[frac_to_mpf(mats_q[k][r][c]) for c in range(D)] for r in range(D)]) for k in range(n)]
        vn_norm = max(abs(mats[n - 1][r, c]) for r in range(D) for c in range(D))
        assert vn_norm >= mp.mpf("0.999999999999999"), f"v_n norm too small at n={n}: {vn_norm}"
        for i in range(n):
            for j in range(i + 1, n):
                comm = mats[i] * mats[j] - mats[j] * mats[i]
                rhs = mp.zeros(D, D)
                for t, val in C[i][j].items():
                    rhs += frac_to_mpf(val) * mats[t]
                diff = comm - rhs
                err = max(abs(diff[r, c]) for r in range(D) for c in range(D))
                scale = max(mp.mpf(1), max(abs(rhs[r, c]) for r in range(D) for c in range(D)))
                rel = err / scale
                if rel > max_rel_err_t1:
                    max_rel_err_t1 = rel
                assert rel < tol, f"T1 50-digit residual too large at n={n} ({i+1},{j+1}): {rel}"
    print(f"[PASS] Theorem 1.1 (13 <= n <= 20): max relative commutator residual = {mp.nstr(max_rel_err_t1, 6)}")

    # 2. Cross-check Proposition 1.2 representation of w_n for 3 <= n <= 20 at lambda = pi
    lam_pi = mp.pi
    max_err_t2 = mp.mpf(0)
    for n in range(3, 21):
        mats = []
        for k in range(1, n + 1):
            M = mp.zeros(n, n)
            for i in range(n - k):
                M[i, i + k] = -(mp.mpf(i) + lam_pi)
            if k >= 2:
                for i in range(n - (k - 1)):
                    M[i, i + k - 1] = mp.mpf(1)
            mats.append(M)
        assert abs(mats[n - 1][0, n - 1] - mp.mpf(1)) < tol
        for p in range(1, n + 1):
            for q in range(p + 1, n + 1):
                comm = mats[p - 1] * mats[q - 1] - mats[q - 1] * mats[p - 1]
                rhs = mp.mpf(q - p) * mats[p + q - 1] if p + q <= n else mp.zeros(n, n)
                diff = comm - rhs
                err = max(abs(diff[r, c]) for r in range(n) for c in range(n))
                if err > max_err_t2:
                    max_err_t2 = err
                assert err < tol
    print(f"[PASS] Proposition 1.2 (3 <= n <= 20, lam=pi): max commutator residual = {mp.nstr(max_err_t2, 6)}")

    # 3. Cross-check Theorem 1.3 polynomial identities at 50 digits (including M_0 * v_gauge = 0)
    rows_p, rhss_p = vzf.build_M0_poly_matrix()
    w_p = vzf.build_w_poly_vector()
    test_pts = [(mp.pi, mp.e), (mp.sqrt(2), mp.mpf(2)), (mp.mpf("1.37"), mp.mpf(3)), (-mp.pi, mp.mpf(10))]
    max_rel_t3 = mp.mpf(0)
    for lam_v, s_v in test_pts:
        M = mp.matrix([[p2_eval_mpf(rows_p[r][c], lam_v, s_v) for c in range(8)] for r in range(8)])
        b = mp.matrix([p2_eval_mpf(rhss_p[r], lam_v, s_v) for r in range(8)])
        w = mp.matrix([p2_eval_mpf(w_p[r], lam_v, s_v) for r in range(8)])
        # Build v_gauge directly from formula
        vg = mp.zeros(8, 1)
        for i in range(8):
            acc = s_v
            for r in range(i + 1):
                acc *= (lam_v + s_v + r)
            for r in range(i, 9):
                if r != i + 1:
                    acc *= (lam_v + r)
            vg[i, 0] = acc
        # w^T M == 0
        wtM = w.T * M
        scale_wtM = max(abs(w[r]) for r in range(8)) * max(abs(M[r, c]) for r in range(8) for c in range(8))
        rel1 = max(abs(wtM[0, c]) for c in range(8)) / scale_wtM
        assert rel1 < tol, f"w^T M residual {rel1}"
        # w^T b == 1200 * lam * (lam+1) * (lam+2) * (s^2 + s + 6)
        wtb = (w.T * b)[0, 0]
        target = mp.mpf(1200) * lam_v * (lam_v + 1) * (lam_v + 2) * (s_v ** 2 + s_v + 6)
        rel2 = abs(wtb - target) / abs(target)
        assert rel2 < tol, f"w^T b residual {rel2}"
        # M * v_gauge == 0
        Mvg = M * vg
        scale_Mvg = max(abs(vg[r, 0]) for r in range(8)) * max(abs(M[r, c]) for r in range(8) for c in range(8))
        rel_g = max(abs(Mvg[r, 0]) for r in range(8)) / scale_Mvg
        assert rel_g < tol, f"M * v_gauge residual {rel_g}"
        # 7x7 minor det M^{(7,0)}
        sub = mp.matrix([[M[r, c] for c in range(1, 8)] for r in range(7)])
        det7 = mp.det(sub)
        exp_det = (
            mp.mpf(3600000)
            * (s_v ** 2) * (s_v + 1) * (s_v + 2)
            * (lam_v ** 2) * (lam_v + 1) * (lam_v + 2) * (lam_v + 3) * ((lam_v + 4) ** 2)
            * (lam_v + 5) * (lam_v + 6) * (lam_v + 7) * ((lam_v + 8) ** 2) * (lam_v + 9)
            * (lam_v + s_v) * (lam_v + s_v + 2) * (lam_v + s_v + 3) * (lam_v + s_v + 4)
        )
        rel3 = abs(det7 - exp_det) / abs(exp_det)
        assert rel3 < tol, f"det7 residual {rel3}"
        max_rel_t3 = max(max_rel_t3, rel1, rel2, rel_g, rel3)
    print(f"[PASS] Theorem 1.3 (50-digit checks at 4 test points): max rel residual = {mp.nstr(max_rel_t3, 6)}")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
