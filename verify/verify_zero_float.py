#!/usr/bin/env python3
"""
Exact zero-float verifier for:
  "Linear Faithful Representations and Filtered-Deformation Obstructions
   for the Burde-Eick-de Graaf Filiform Lie Algebras" (Lluis Eriksson, 2026)

Covers:
  1. Self-AST gate: (float_calls=0, float_lits=0, banned_imports=0).
  2. Proposition 2.1 (Witt-basis presentation): Jacobi identity in the original
     Burde-Eick-de Graaf basis (e_1..e_n) and exact equivalence with the
     weight-shift Delta = n - 11 Witt basis (v_1..v_n) for all 13 <= n <= 25,
     plus exact verification of all 14 normalized perturbation polynomials
     c_{i,j}(n)/(n-6)! and the 3 shift-2*Delta terms at n = 13.
  3. Theorem 1 (Sharp linear upper bound mu(f_n) <= n + 15 for all n >= 13):
     - Exact Q[n] symbolic verification of all 55 finite-window 1-cocycle
       equations (1 <= i < j <= 11) and eta_n(v_11) = 0 for ALL n >= 15.
     - Exact n-independent U_12 submodule computation (dim U_12 = 23,
       dim((U_12 + R_n)/R_n) = 16, v_2.(v_8.u_12) = -224 (v_1^*)^2).
     - Exact Q verification of the 1-cocycle delta_n, dim(W_n) = n + 16,
       (v_1^*)^2, (v_2^*)^2 in W_n^{f_n}, dim(W_bar_n) = n + 14, and full
       (n+15) x (n+15) strictly upper-triangular faithful Lie homomorphism
       Phi_bar_n : f_n -> n_{n+15}(Q) for EVERY 13 <= n <= 25 (including
       explicit n = 13 and n = 14 certificates).
  4. Theorem 2 (Exact Witt contrast mu(w_n) = n for all n >= 3):
     - Exact Q matrix verification of the faithful n x n nilpotent
       representation X_1 = D_1(lam), X_k = S_{k-1} + D_k(lam) for 3 <= n <= 25
       at multiple rational values of lam.
  5. Theorem 3 (All-orders filtered-deformation obstruction for V_{lam, 0}):
     - Exact Q[lam, s] bivariate polynomial verification of:
       (a) M_0(lam, s) * v_gauge(lam, s) = 0 (all 8 rows),
       (b) exact 7x7 minor det M_0^{(7,0)}(lam, s) = 3600000 * s^2*(s+1)*(s+2)
           * lam^2 * (lam+1)*(lam+2)*(lam+3)*(lam+4)^2*(lam+5)*(lam+6)
           * (lam+7)*(lam+8)^2*(lam+9) * (lam+s)*(lam+s+2)*(lam+s+3)*(lam+s+4),
       (c) w(lam, Delta)^T * M_0(lam, Delta) = 0 (all 8 columns),
       (d) w(lam, Delta)^T * b(lam, Delta) = 1200 * lam*(lam+1)*(lam+2)*(Delta^2 + Delta + 6).
"""

import ast
from fractions import Fraction
from math import comb, factorial


# ---------------------------------------------------------------------------
# 0. Self-AST Zero-Float Gate
# ---------------------------------------------------------------------------
BANNED_IMPORTS = {"numpy", "scipy", "mpmath", "sympy", "torch", "jax", "decimal"}


def check_ast_zero_float(filepath):
    with open(filepath, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=filepath)
    float_calls = 0
    float_lits = 0
    banned = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in BANNED_IMPORTS:
                    banned.append(root)
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in BANNED_IMPORTS:
                    banned.append(root)
    return float_calls, float_lits, len(banned)


# ---------------------------------------------------------------------------
# 1. Exact Univariate Q[n] and Bivariate Q[x, y] Polynomial Arithmetic
# ---------------------------------------------------------------------------
def p1_add(a, b, s=Fraction(1)):
    out = dict(a)
    for d, v in b.items():
        nv = out.get(d, Fraction(0)) + s * v
        if nv == 0:
            out.pop(d, None)
        else:
            out[d] = nv
    return out


def p1_mul(a, b):
    out = {}
    for d1, v1 in a.items():
        for d2, v2 in b.items():
            d = d1 + d2
            nv = out.get(d, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(d, None)
            else:
                out[d] = nv
    return out


def p1_scale(a, c):
    if c == 0:
        return {}
    return {d: v * c for d, v in a.items() if v * c != 0}


def p1_from_coeffs(coeffs):
    return {k: Fraction(v) for k, v in enumerate(coeffs) if v != 0}


def p1_eval(a, val):
    val = Fraction(val)
    acc = Fraction(0)
    for d, v in a.items():
        acc += v * (val ** d)
    return acc


def p2_add(a, b, s=Fraction(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + s * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p2_mul(a, b):
    out = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def p2_scale(a, c):
    if c == 0:
        return {}
    c = Fraction(c)
    return {k: v * c for k, v in a.items() if v * c != 0}


def p2_const(c):
    c = Fraction(c)
    return {} if c == 0 else {(0, 0): c}


def p2_var_y():
    return {(0, 1): Fraction(1)}


def p2_lin(cx, cy, cc):
    out = {}
    if cx != 0:
        out[(1, 0)] = Fraction(cx)
    if cy != 0:
        out[(0, 1)] = Fraction(cy)
    if cc != 0:
        out[(0, 0)] = Fraction(cc)
    return out


def p2_det_laplace(mat):
    """Exact fraction-free determinant over Q[x, y] via memoized Laplace expansion."""
    m = len(mat)
    memo = {}

    def rec(row, mask):
        if row == m:
            return p2_const(1)
        key = (row, mask)
        if key in memo:
            return memo[key]
        acc = {}
        sgn = Fraction(1)
        for col in range(m):
            if not (mask & (1 << col)):
                entry = mat[row][col]
                if entry:
                    sub = rec(row + 1, mask | (1 << col))
                    if sub:
                        acc = p2_add(acc, p2_mul(entry, sub), sgn)
                sgn = -sgn
        memo[key] = acc
        return acc

    return rec(0, 0)


# ---------------------------------------------------------------------------
# 2. Burde-Eick-de Graaf Filiform Algebras f_n (Original & Witt Bases)
# ---------------------------------------------------------------------------
def build_fn_original(n):
    """Build exact structure constants C[i][j][r] of f_n in original basis e_1..e_n (0-indexed)."""
    assert n >= 13
    alpha = {}
    for l in range(2, (n - 1) // 2 + 1):
        alpha[(l, 2 * l + 1)] = Fraction(3, comb(l, 2) * comb(2 * l - 1, l - 1))
    alpha[(3, n - 4)] = Fraction(1)
    alpha[(4, n - 2)] = Fraction(1, 7) + Fraction(10, 21) * Fraction((n - 7) * (n - 8), (n - 4) * (n - 5))
    if n == 13:
        alpha[(4, 13)] = Fraction(22105, 15246)
    alpha[(5, n)] = (
        Fraction(1, 42)
        - Fraction(70 * (n - 8), 11 * (n - 2) * (n - 3) * (n - 4) * (n - 5))
        + Fraction(25 * (n - 6) * (n - 7) * (n - 8), 99 * (n - 2) * (n - 3) * (n - 4))
        + Fraction(5 * (n - 5) * (n - 6), 66 * (n - 2) * (n - 3))
        - Fraction(65 * (n - 7) * (n - 8), 1386 * (n - 4) * (n - 5))
    )
    C = [[{} for _ in range(n)] for _ in range(n)]
    for i in range(2, n):
        C[0][i - 1][i] = Fraction(1)
        C[i - 1][0][i] = Fraction(-1)
    for i in range(2, n + 1):
        for j in range(i + 1, n + 1):
            for r in range(1, n + 1):
                s = Fraction(0)
                for l in range(0, (j - i - 1) // 2 + 1):
                    val = alpha.get((i + l, r - j + i + 2 * l + 1), Fraction(0))
                    if val != 0:
                        s += ((-1) ** l) * comb(j - i - l - 1, l) * val
                if s != 0:
                    C[i - 1][j - 1][r - 1] = s
                    C[j - 1][i - 1][r - 1] = -s
    return C


def scale_witt(k):
    return Fraction(1) if k == 1 else Fraction(6 * factorial(k - 2))


def rescale_to_witt(C_orig):
    """Apply v_1 = e_1, v_k = (1 / (6*(k-2)!)) e_k (2 <= k <= n)."""
    n = len(C_orig)
    C = [[{} for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for r, val in C_orig[i][j].items():
                nv = val * scale_witt(r + 1) / (scale_witt(i + 1) * scale_witt(j + 1))
                if nv != 0:
                    C[i][j][r] = nv
    return C


# Exact 14 normalized perturbation polynomials c_{i,j}(n) / (n-6)! in Q[n]
PERT_POLYS = {
    (2, 5): p1_scale(p1_from_coeffs([-1]), Fraction(1, 36)),
    (3, 4): p1_scale(p1_from_coeffs([1]), Fraction(1, 12)),
    (2, 6): p1_scale(p1_from_coeffs([5, -1]), Fraction(1, 72)),
    (3, 5): p1_scale(p1_from_coeffs([-5, 1]), Fraction(1, 36)),
    (2, 7): p1_scale(p1_from_coeffs([-64, 39, -5]), Fraction(1, 1512)),
    (3, 6): p1_scale(p1_from_coeffs([-50, -3, 2]), Fraction(1, 756)),
    (4, 5): p1_scale(p1_from_coeffs([620, -177, 13]), Fraction(1, 1512)),
    (2, 8): p1_scale(p1_mul(p1_from_coeffs([-3, 1]), p1_from_coeffs([4, 5, -1])), Fraction(1, 2016)),
    (3, 7): p1_scale(p1_mul(p1_from_coeffs([-3, 1]), p1_from_coeffs([-164, 33, -1])), Fraction(1, 3024)),
    (4, 6): p1_scale(p1_mul(p1_from_coeffs([-3, 1]), p1_from_coeffs([620, -177, 13])), Fraction(1, 6048)),
    (2, 9): p1_scale(p1_from_coeffs([-592, -1586, 361, 110, -21]), Fraction(1, 399168)),
    (3, 8): p1_scale(p1_from_coeffs([8896, 13082, -7873, 1210, -51]), Fraction(1, 399168)),
    (4, 7): p1_scale(p1_from_coeffs([-30544, 9314, 503, -374, 29]), Fraction(1, 133056)),
    (5, 6): p1_scale(p1_from_coeffs([234560, -138134, 32311, -3454, 141]), Fraction(1, 399168)),
}

PERT_EXTRA_13 = {
    (2, 7): Fraction(884200, 11),
    (3, 6): Fraction(-4421000, 11),
    (4, 5): Fraction(8842000, 11),
}


def build_fn_witt_closed(n):
    """Build f_n directly from Proposition 2.1 closed-form Witt-basis formulas."""
    assert n >= 13
    Delta = n - 11
    fac = factorial(n - 6)
    C = [[{} for _ in range(n)] for _ in range(n)]
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            if i + j <= n:
                C[i - 1][j - 1][i + j - 1] = Fraction(j - i)
                C[j - 1][i - 1][i + j - 1] = Fraction(i - j)
            if (i, j) in PERT_POLYS:
                val = p1_eval(PERT_POLYS[(i, j)], n) * fac
                r = i + j + Delta
                C[i - 1][j - 1][r - 1] = C[i - 1][j - 1].get(r - 1, Fraction(0)) + val
                C[j - 1][i - 1][r - 1] = C[j - 1][i - 1].get(r - 1, Fraction(0)) - val
            if n == 13 and (i, j) in PERT_EXTRA_13:
                val = PERT_EXTRA_13[(i, j)]
                C[i - 1][j - 1][12] = C[i - 1][j - 1].get(12, Fraction(0)) + val
                C[j - 1][i - 1][12] = C[j - 1][i - 1].get(12, Fraction(0)) - val
    return C


def check_jacobi(C):
    n = len(C)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                acc = {}
                for (a, b, c) in ((i, j, k), (j, k, i), (k, i, j)):
                    for t, v1 in C[a][b].items():
                        for r, v2 in C[t][c].items():
                            acc[r] = acc.get(r, Fraction(0)) + v1 * v2
                for r, val in acc.items():
                    if val != 0:
                        raise AssertionError(f"Jacobi failed at ({i+1},{j+1},{k+1}) coord {r+1}: {val}")


# ---------------------------------------------------------------------------
# 3. Theorem 1 Verification (Symbolic All n >= 15 + Exact Q for 13 <= n <= 25)
# ---------------------------------------------------------------------------
def witt_act_pair(k, a, b):
    res = {}
    if a > k:
        p = (a - k, b) if a - k <= b else (b, a - k)
        res[p] = res.get(p, 0) - (a - 2 * k)
    if b > k:
        p = (a, b - k) if a <= b - k else (b - k, a)
        res[p] = res.get(p, 0) - (b - 2 * k)
    return {p: v for p, v in res.items() if v != 0}


def verify_theorem1_symbolic_all_n_ge_15():
    """Verify all 55 finite-window 1-cocycle equations over Q[n] (cleared by (n-1)) for ALL n >= 15."""
    def A_num(k):
        return p1_from_coeffs([1 - 2 * k, 1])

    def A_shift_num(ssum):
        return p1_from_coeffs([23 - 2 * ssum, -1])

    P_poly = p1_mul(p1_from_coeffs([-12, 1]), p1_mul(p1_from_coeffs([116, -21, 1]), p1_from_coeffs([59, -12, 1])))
    Q_num = p1_scale(P_poly, Fraction(1, 57081024))
    c210_num = p1_scale(p1_from_coeffs([293096, -914949, 24750, 66914, -830, -1205]), Fraction(1, 285405120))
    nm1 = p1_from_coeffs([-1, 1])

    def act_poly(k, vec):
        out = {}
        for (a, b), poly in vec.items():
            for p, coeff in witt_act_pair(k, a, b).items():
                out[p] = p1_add(out.get(p, {}), poly, Fraction(coeff))
                if not out[p]:
                    del out[p]
        return out

    eta = {1: {}}
    eta[2] = {
        (2, 10): c210_num,
        (3, 9): p1_scale(Q_num, Fraction(-32)),
        (4, 8): p1_scale(Q_num, Fraction(56)),
        (5, 7): p1_scale(Q_num, Fraction(544, 5)),
        (6, 6): p1_scale(Q_num, Fraction(-137)),
    }
    for k in range(2, 10):
        a1 = act_poly(1, eta[k])
        jp = 11 - k
        if 2 <= jp <= 9 and jp != k:
            sgn = Fraction(1) if k < jp else Fraction(-1)
            pval = p1_mul(nm1, p1_scale(PERT_POLYS[(min(k, jp), max(k, jp))], sgn))
            p = (2, jp) if 2 <= jp else (jp, 2)
            a1[p] = p1_add(a1.get(p, {}), pval)
            if not a1[p]:
                del a1[p]
        eta[k + 1] = {p: p1_scale(poly, Fraction(1, k - 1)) for p, poly in a1.items() if poly}
    eta[11] = {}

    a1_10 = act_poly(1, eta[10])
    assert not a1_10, f"eta(v_11) not identically zero: {a1_10}"

    def defect_num(i, j):
        r = 12 - i - j
        out = {}
        if r >= 2:
            t1 = {}
            if i >= 2 and i != r and (min(i, r), max(i, r)) in PERT_POLYS:
                sgn = Fraction(1) if i < r else Fraction(-1)
                t1 = p1_mul(A_num(j), p1_scale(PERT_POLYS[(min(i, r), max(i, r))], -sgn))
            t2 = {}
            if j >= 2 and j != r and (min(j, r), max(j, r)) in PERT_POLYS:
                sgn = Fraction(1) if j < r else Fraction(-1)
                t2 = p1_mul(A_num(i), p1_scale(PERT_POLYS[(min(j, r), max(j, r))], sgn))
            t3 = {}
            if (i, j) in PERT_POLYS:
                t3 = p1_scale(p1_mul(PERT_POLYS[(i, j)], A_shift_num(i + j)), Fraction(-1))
            val = p1_add(p1_add(t1, t2), t3)
            if val:
                p = (2, r) if 2 <= r else (r, 2)
                out[p] = val
        elif i + j == 11 and (i, j) in PERT_POLYS:
            out[(1, 2)] = p1_mul(nm1, PERT_POLYS[(i, j)])
        return out

    checked = 0
    for i in range(1, 12):
        for j in range(i + 1, 12):
            lhs = act_poly(i, eta[j])
            for p, poly in act_poly(j, eta[i]).items():
                lhs[p] = p1_add(lhs.get(p, {}), poly, Fraction(-1))
                if not lhs[p]:
                    del lhs[p]
            if i + j <= 10:
                for p, poly in eta[i + j].items():
                    lhs[p] = p1_add(lhs.get(p, {}), poly, Fraction(-(j - i)))
                    if not lhs[p]:
                        del lhs[p]
            for p, poly in defect_num(i, j).items():
                lhs[p] = p1_add(lhs.get(p, {}), poly)
                if not lhs[p]:
                    del lhs[p]
            assert not lhs, f"Symbolic cocycle failed at ({i},{j}): {lhs}"
            checked += 1
    assert checked == 55
    return checked


def verify_U12_universal():
    """Verify exact n-independent U_12 submodule properties in Sym^2(w_9^*)."""
    pairs = [(a, b) for a in range(1, 10) for b in range(a, 10) if a + b <= 12]
    pidx = {p: i for i, p in enumerate(pairs)}

    def wact(k, vec):
        out = {}
        for (a, b), val in vec.items():
            for p, coeff in witt_act_pair(k, a, b).items():
                out[p] = out.get(p, Fraction(0)) + coeff * val
        return {p: v for p, v in out.items() if v != 0}

    u12 = {(3, 9): Fraction(-32), (4, 8): Fraction(56), (5, 7): Fraction(544, 5), (6, 6): Fraction(-137)}
    hit = wact(2, wact(8, u12))
    assert hit == {(1, 1): Fraction(-224)}, f"Unexpected hit: {hit}"

    piv = {}
    q = [dict(u12)]
    while q:
        v = q.pop(0)
        while v:
            col = min(v.keys(), key=lambda p: pidx[p])
            if col in piv:
                pr = piv[col]
                f = v[col]
                for kk, vv in pr.items():
                    nv = v.get(kk, Fraction(0)) - f * vv
                    if nv == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv
            else:
                inv = Fraction(1) / v[col]
                nv = {kk: vv * inv for kk, vv in v.items()}
                piv[col] = nv
                for k in range(1, 10):
                    img = wact(k, nv)
                    if img:
                        q.append(img)
                break
    assert len(piv) == 23
    rail = {(1, 2)} | {(2, b) for b in range(2, 10)}
    piv_all = {p: {p: Fraction(1)} for p in rail}
    extra = 0
    for col, nv in sorted(piv.items(), key=lambda x: pidx[x[0]]):
        v = dict(nv)
        while v:
            c = min(v.keys(), key=lambda p: pidx[p])
            if c in piv_all:
                pr = piv_all[c]
                f = v[c]
                for kk, vv in pr.items():
                    nv2 = v.get(kk, Fraction(0)) - f * vv
                    if nv2 == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv2
            else:
                inv = Fraction(1) / v[c]
                piv_all[c] = {kk: vv * inv for kk, vv in v.items()}
                extra += 1
                break
    assert extra == 16
    assert (1, 1) in piv_all and (2, 2) in piv_all
    return len(piv), extra


# Exact certificates for n = 13 and n = 14 (1-indexed pairs)
DELTA2_CERT_13 = {
    (2, 12): Fraction(5, 6),
    (2, 8): Fraction(695384100, 17303),
    (2, 10): Fraction(-2302237, 4719),
    (3, 7): Fraction(134400, 17303),
    (3, 9): Fraction(-320, 1573),
    (4, 6): Fraction(-168000, 17303),
    (4, 8): Fraction(560, 1573),
    (5, 5): Fraction(112000, 17303),
    (5, 7): Fraction(1088, 1573),
    (6, 6): Fraction(-1370, 1573),
}

DELTA2_CERT_14 = {
    (2, 13): Fraction(11, 13),
    (2, 7): Fraction(53761746560, 61347),
    (2, 10): Fraction(-336010916, 61347),
    (3, 9): Fraction(-111360, 20449),
    (4, 8): Fraction(194880, 20449),
    (5, 7): Fraction(378624, 20449),
    (6, 6): Fraction(-476760, 20449),
}


def build_theorem1_rep_matrices(n, C_witt=None, delta2_override=None):
    """
    Construct the explicit (n+15) x (n+15) faithful nilpotent representation
    Phi_bar_n : f_n -> n_{n+15}(Q) on (W_n / span((v1*)^2, (v2*)^2)) (+) Q u_0.
    """
    if C_witt is None:
        C_witt = build_fn_witt_closed(n)
    V_pairs = sorted(
        set([(1, b) for b in range(1, n)] + [(a, b) for a in range(n) for b in range(a, n) if a + b <= 10]),
        key=lambda p: (p[0] + p[1], p[0], p[1]),
    )
    pidx = {p: i for i, p in enumerate(V_pairs)}
    ad_star = []
    for k in range(n):
        m = {}
        for j in range(n):
            for r, val in C_witt[k][j].items():
                m.setdefault(r, []).append((j, -val))
        ad_star.append(m)
    S2 = []
    for k in range(n):
        M = {}
        for idx, (a, b) in enumerate(V_pairs):
            for j, v in ad_star[k].get(a, []):
                p = (j, b) if j <= b else (b, j)
                M[(pidx[p], idx)] = M.get((pidx[p], idx), Fraction(0)) + v
            for j, v in ad_star[k].get(b, []):
                p = (a, j) if a <= j else (j, a)
                M[(pidx[p], idx)] = M.get((pidx[p], idx), Fraction(0)) + v
        S2.append({kk: vv for kk, vv in M.items() if vv != 0})

    def act_f(k, vec):
        out = {}
        for (r, c), v in S2[k].items():
            if c in vec:
                out[r] = out.get(r, Fraction(0)) + v * vec[c]
        return {r: v for r, v in out.items() if v != 0}

    delta = [None] * n
    delta[0] = {pidx[(1, n - 1)]: Fraction(1)}
    if delta2_override is not None:
        delta[1] = {pidx[(a - 1, b - 1)]: v for (a, b), v in delta2_override.items()}
    elif n == 13:
        delta[1] = {pidx[(a - 1, b - 1)]: v for (a, b), v in DELTA2_CERT_13.items()}
    elif n == 14:
        delta[1] = {pidx[(a - 1, b - 1)]: v for (a, b), v in DELTA2_CERT_14.items()}
    else:
        fac = factorial(n - 6)
        Pn = (n - 12) * (n * n - 21 * n + 116) * (n * n - 12 * n + 59)
        Qn = Fraction(fac * Pn, 57081024 * (n - 1))
        c210 = Fraction(-fac * (1205 * n**5 + 830 * n**4 - 66914 * n**3 - 24750 * n**2 + 914949 * n - 293096), 285405120 * (n - 1))
        delta[1] = {
            pidx[(1, n - 2)]: Fraction(n - 3, n - 1),
            pidx[(1, 9)]: c210,
            pidx[(2, 8)]: -32 * Qn,
            pidx[(3, 7)]: 56 * Qn,
            pidx[(4, 6)]: Fraction(544, 5) * Qn,
            pidx[(5, 5)]: -137 * Qn,
        }
    for k in range(2, n):
        a1 = act_f(0, delta[k - 1])
        a2 = act_f(k - 1, delta[0])
        delta[k] = {
            r: (a1.get(r, Fraction(0)) - a2.get(r, Fraction(0))) / (k - 1)
            for r in set(a1) | set(a2)
            if a1.get(r, Fraction(0)) != a2.get(r, Fraction(0))
        }

    for i in range(n):
        for j in range(i + 1, n):
            lhs = {}
            for t, val in C_witt[i][j].items():
                for r, dv in delta[t].items():
                    lhs[r] = lhs.get(r, Fraction(0)) + val * dv
            ai = act_f(i, delta[j])
            aj = act_f(j, delta[i])
            for r in set(lhs) | set(ai) | set(aj):
                assert lhs.get(r, Fraction(0)) == ai.get(r, Fraction(0)) - aj.get(r, Fraction(0)), (
                    f"Cocycle failed n={n} ({i+1},{j+1})"
                )
    assert delta[n - 1] == {pidx[(0, 1)]: Fraction(-1)}

    pivW = {}
    q = [dict(v) for v in delta if v]
    while q:
        v = q.pop(0)
        while v:
            col = max(v.keys())
            if col in pivW:
                pr = pivW[col]
                f = v[col]
                for kk, vv in pr.items():
                    nv = v.get(kk, Fraction(0)) - f * vv
                    if nv == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv
            else:
                inv = Fraction(1) / v[col]
                nv = {kk: vv * inv for kk, vv in v.items()}
                pivW[col] = nv
                for k in range(n):
                    img = act_f(k, nv)
                    if img:
                        q.append(img)
                break
    assert len(pivW) == n + 16, f"Expected dim W_{n} = {n+16}, got {len(pivW)}"

    idx11 = pidx[(0, 0)]
    idx22 = pidx[(1, 1)]
    idx12 = pidx[(0, 1)]
    for k in range(n):
        assert act_f(k, {idx11: Fraction(1)}) == {}
        assert act_f(k, {idx22: Fraction(1)}) == {}
        assert act_f(k, {idx12: Fraction(1)}) == {}

    def reduce_in_W(vec):
        v = dict(vec)
        for col in sorted(pivW.keys(), reverse=True):
            if col in v:
                f = v[col]
                for kk, vv in pivW[col].items():
                    nv = v.get(kk, Fraction(0)) - f * vv
                    if nv == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv
        assert not v, f"Vector not in W_n: {v}"

    reduce_in_W({idx11: Fraction(1)})
    reduce_in_W({idx22: Fraction(1)})
    reduce_in_W({idx12: Fraction(1)})

    pivQ = {idx11: {idx11: Fraction(1)}, idx22: {idx22: Fraction(1)}}
    quot_basis = []
    quot_piv_cols = []
    for col_w in sorted(pivW.keys()):
        v = dict(pivW[col_w])
        while v:
            col = max(v.keys())
            if col in pivQ:
                pr = pivQ[col]
                f = v[col]
                for kk, vv in pr.items():
                    nv = v.get(kk, Fraction(0)) - f * vv
                    if nv == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv
            else:
                inv = Fraction(1) / v[col]
                nv = {kk: vv * inv for kk, vv in v.items()}
                pivQ[col] = nv
                quot_basis.append(nv)
                quot_piv_cols.append(col)
                break
    assert len(quot_basis) == n + 14

    order = sorted(range(len(quot_basis)), key=lambda idx: quot_piv_cols[idx])
    piv_order = sorted(pivQ.keys(), reverse=True)
    col_to_qidx = {c: i for i, c in enumerate(quot_piv_cols)}
    inv_order = [0] * len(order)
    for new_i, old_i in enumerate(order):
        inv_order[old_i] = new_i

    def coords_in_quot(vec):
        v = dict(vec)
        c = {}
        for col in piv_order:
            if col in v:
                f = v[col]
                if col in col_to_qidx:
                    c[inv_order[col_to_qidx[col]]] = f
                for kk, vv in pivQ[col].items():
                    nv = v.get(kk, Fraction(0)) - f * vv
                    if nv == 0:
                        v.pop(kk, None)
                    else:
                        v[kk] = nv
        assert not v
        return {r: val for r, val in c.items() if val != 0}

    D_rep = n + 15
    mats = []
    for k in range(n):
        M = [[Fraction(0)] * D_rep for _ in range(D_rep)]
        for new_j, old_j in enumerate(order):
            img = act_f(k, quot_basis[old_j])
            cs = coords_in_quot(img)
            for r, val in cs.items():
                M[r][new_j] = val
        cs_d = coords_in_quot(delta[k])
        for r, val in cs_d.items():
            M[r][D_rep - 1] = val
        mats.append(M)

    for k in range(n):
        M = mats[k]
        for r in range(D_rep):
            for c in range(r + 1):
                assert M[r][c] == 0, f"Not strictly upper triangular n={n} v_{k+1} at ({r},{c})={M[r][c]}"

    def mat_mul(A, B):
        out = [[Fraction(0)] * D_rep for _ in range(D_rep)]
        for r in range(D_rep):
            Ar = A[r]
            for m in range(r + 1, D_rep):
                arm = Ar[m]
                if arm != 0:
                    Bm = B[m]
                    for c in range(m + 1, D_rep):
                        if Bm[c] != 0:
                            out[r][c] += arm * Bm[c]
        return out

    for i in range(n):
        for j in range(i + 1, n):
            AB = mat_mul(mats[i], mats[j])
            BA = mat_mul(mats[j], mats[i])
            for r in range(D_rep):
                for c in range(D_rep):
                    lhs = AB[r][c] - BA[r][c]
                    rhs = Fraction(0)
                    for t, val in C_witt[i][j].items():
                        rhs += val * mats[t][r][c]
                    assert lhs == rhs, f"Homomorphism failed n={n} ({i+1},{j+1}) at ({r},{c})"

    assert any(mats[n - 1][r][D_rep - 1] != 0 for r in range(D_rep)), f"v_n killed for n={n}!"
    return mats, len(pivW), len(quot_basis), delta


# ---------------------------------------------------------------------------
# 4. Theorem 2 Verification: mu(w_n) = n for all 3 <= n <= 25
# ---------------------------------------------------------------------------
def build_wn_rep(n, lam):
    lam = Fraction(lam)
    mats = []
    for k in range(1, n + 1):
        M = [[Fraction(0)] * n for _ in range(n)]
        for i in range(n - k):
            M[i][i + k] = -(i + lam)
        if k >= 2:
            for i in range(n - (k - 1)):
                M[i][i + k - 1] = Fraction(1)
        mats.append(M)
    return mats


def verify_theorem2():
    for n in range(3, 26):
        for lam in (Fraction(0), Fraction(1), Fraction(-3, 5)):
            mats = build_wn_rep(n, lam)
            for M in mats:
                for r in range(n):
                    for c in range(r + 1):
                        assert M[r][c] == 0
            assert mats[n - 1][0][n - 1] == Fraction(1)
            for p in range(1, n + 1):
                for q in range(p + 1, n + 1):
                    Mp = mats[p - 1]
                    Mq = mats[q - 1]
                    for r in range(n):
                        for c in range(r + 1, n):
                            comm = Fraction(0)
                            for m in range(r + 1, c):
                                comm += Mp[r][m] * Mq[m][c] - Mq[r][m] * Mp[m][c]
                            target = Fraction(q - p) * mats[p + q - 1][r][c] if p + q <= n else Fraction(0)
                            assert comm == target, f"w_{n} bracket failed at ({p},{q})"


# ---------------------------------------------------------------------------
# 5. Theorem 3 Verification: Exact Bivariate Identities over Q[lam, s]
# ---------------------------------------------------------------------------
def build_M0_poly_matrix():
    """Build exact 8x8 matrix M_0(lam, s) and rhs b(lam, s) over Q[lam, s] (scaled by 60)."""
    Y = {2: [[p2_const(1 if j == i else 0) for j in range(8)] for i in range(8)]}
    for k in range(2, 7):
        prev = Y[k]
        nxt = []
        inv = Fraction(1, k - 1)
        for i in range(len(prev) - 1):
            c1 = p2_lin(-1, 0, -i)
            c2 = p2_lin(1, 1, i + k)
            row = []
            for j in range(8):
                val = p2_add(p2_mul(c1, prev[i + 1][j]), p2_mul(c2, prev[i][j]))
                row.append(p2_scale(val, inv))
            nxt.append(row)
        Y[k + 1] = nxt

    rows = []
    rhss = []
    for p, q, cpq, cnt in ((2, 3, Fraction(0), 5), (2, 5, Fraction(-1), 3)):
        for i in range(cnt):
            row = []
            for j in range(8):
                t1 = p2_mul(p2_lin(-1, 0, -i), Y[q][i + p][j])
                t2 = p2_mul(p2_lin(1, 1, i + q), Y[q][i][j])
                t3 = p2_mul(p2_lin(-1, -1, -(i + p)), Y[p][i][j])
                t4 = p2_mul(p2_lin(1, 0, i), Y[p][i + q][j])
                t5 = p2_scale(Y[p + q][i][j], Fraction(-(q - p)))
                tot = p2_add(p2_add(p2_add(t1, t2), p2_add(t3, t4)), t5)
                row.append(p2_scale(tot, Fraction(60)))
            rows.append(row)
            rhss.append(p2_scale(p2_lin(-1, 0, -i), Fraction(60) * cpq))
    return rows, rhss


def build_w_poly_vector():
    """Exact primitive 8-term left-kernel vector w(lam, Delta) in Z[lam, Delta]^8."""
    def L(cx, cy, cc):
        return p2_lin(cx, cy, cc)

    def prod(factors):
        acc = p2_const(1)
        for f in factors:
            acc = p2_mul(acc, f)
        return acc

    w0 = prod([
        p2_const(-1), L(1, 0, 1), L(1, 0, 2), L(1, 1, 1), L(1, 1, 5),
        {(0, 2): Fraction(3), (1, 1): Fraction(6), (0, 1): Fraction(31), (2, 0): Fraction(3), (1, 0): Fraction(31), (0, 0): Fraction(86)},
    ])
    w1 = prod([
        L(1, 0, 0), L(1, 0, 2), L(1, 1, 6),
        {(1, 2): Fraction(12), (0, 2): Fraction(21), (2, 1): Fraction(24), (1, 1): Fraction(155), (0, 1): Fraction(224),
         (3, 0): Fraction(12), (2, 0): Fraction(134), (1, 0): Fraction(519), (0, 0): Fraction(655)},
    ])
    w2 = prod([
        p2_const(-1), L(1, 0, 0), L(1, 0, 1),
        {(2, 2): Fraction(18), (1, 2): Fraction(101), (0, 2): Fraction(166),
         (3, 1): Fraction(36), (2, 1): Fraction(425), (1, 1): Fraction(1658), (0, 1): Fraction(2276),
         (4, 0): Fraction(18), (3, 0): Fraction(324), (2, 0): Fraction(2207), (1, 0): Fraction(6741), (0, 0): Fraction(7990)},
    ])
    w3 = prod([
        L(1, 0, 0), L(1, 0, 1), L(1, 0, 2),
        {(2, 1): Fraction(12), (1, 1): Fraction(103), (0, 1): Fraction(250),
         (3, 0): Fraction(12), (2, 0): Fraction(190), (1, 0): Fraction(1023), (0, 0): Fraction(1910)},
    ])
    w4 = prod([
        p2_const(-1), L(1, 0, 0), L(1, 0, 1), L(1, 0, 2), L(1, 0, 8),
        {(2, 0): Fraction(3), (1, 0): Fraction(23), (0, 0): Fraction(50)},
    ])
    w5 = prod([p2_const(20), L(1, 0, 1), L(1, 0, 2), L(1, 1, 1), L(1, 1, 5)])
    w6 = prod([
        p2_const(-20), L(1, 0, 0), L(1, 0, 2),
        {(1, 1): Fraction(2), (0, 1): Fraction(5), (2, 0): Fraction(2), (1, 0): Fraction(18), (0, 0): Fraction(31)},
    ])
    w7 = prod([p2_const(20), L(1, 0, 0), L(1, 0, 1), L(1, 0, 4), L(1, 0, 8)])
    return [w0, w1, w2, w3, w4, w5, w6, w7]


def verify_theorem3_symbolic():
    rows, rhss = build_M0_poly_matrix()
    w = build_w_poly_vector()

    for col in range(8):
        acc = {}
        for r in range(8):
            acc = p2_add(acc, p2_mul(w[r], rows[r][col]))
        assert not acc, f"w^T M_0 nonzero at col {col}: {acc}"

    dot = {}
    for r in range(8):
        dot = p2_add(dot, p2_mul(w[r], rhss[r]))
    target_dot = p2_const(1200)
    for f in (
        p2_lin(1, 0, 0),
        p2_lin(1, 0, 1),
        p2_lin(1, 0, 2),
        {(0, 2): Fraction(1), (0, 1): Fraction(1), (0, 0): Fraction(6)},
    ):
        target_dot = p2_mul(target_dot, f)
    assert dot == target_dot, f"w^T b mismatch: {dot} vs {target_dot}"

    v_gauge = []
    for i in range(8):
        acc = p2_var_y()
        for r in range(i + 1):
            acc = p2_mul(acc, p2_lin(1, 1, r))
        for r in range(i, 9):
            if r != i + 1:
                acc = p2_mul(acc, p2_lin(1, 0, r))
        v_gauge.append(acc)
    for r in range(8):
        acc = {}
        for c in range(8):
            acc = p2_add(acc, p2_mul(rows[r][c], v_gauge[c]))
        assert not acc, f"M_0 * v_gauge nonzero at row {r}: {acc}"

    sub = [[rows[r][c] for c in range(1, 8)] for r in range(7)]
    det7 = p2_det_laplace(sub)
    expected = p2_const(3600000)
    factors = [
        p2_lin(0, 1, 0), p2_lin(0, 1, 0), p2_lin(0, 1, 1), p2_lin(0, 1, 2),
        p2_lin(1, 0, 0), p2_lin(1, 0, 0), p2_lin(1, 0, 1), p2_lin(1, 0, 2),
        p2_lin(1, 0, 3), p2_lin(1, 0, 4), p2_lin(1, 0, 4), p2_lin(1, 0, 5),
        p2_lin(1, 0, 6), p2_lin(1, 0, 7), p2_lin(1, 0, 8), p2_lin(1, 0, 8),
        p2_lin(1, 0, 9), p2_lin(1, 1, 0), p2_lin(1, 1, 2), p2_lin(1, 1, 3),
        p2_lin(1, 1, 4),
    ]
    for f in factors:
        expected = p2_mul(expected, f)
    assert det7 == expected, "7x7 minor mismatch!"


def main():
    fc, fl, bi = check_ast_zero_float(__file__)
    assert (fc, fl, bi) == (0, 0, 0), f"AST gate failed: {(fc, fl, bi)}"
    print(f"[PASS] Self-AST zero-float gate: (float_calls={fc}, float_lits={fl}, banned_imports={bi})")

    for n in range(13, 26):
        C_orig = build_fn_original(n)
        check_jacobi(C_orig)
        C_witt_from_orig = rescale_to_witt(C_orig)
        C_witt_closed = build_fn_witt_closed(n)
        assert C_witt_from_orig == C_witt_closed, f"Witt-basis mismatch at n={n}"
    print("[PASS] Proposition 2.1: Jacobi identity & exact Witt-basis equivalence verified for 13 <= n <= 25")

    n_eqs = verify_theorem1_symbolic_all_n_ge_15()
    dim_u12, dim_mod = verify_U12_universal()
    print(f"[PASS] Theorem 1 (symbolic all n >= 15): all {n_eqs} Q[n] cocycle eqs + eta(v_11)=0; dim(U_12)={dim_u12}, mod rail={dim_mod}")

    for n in range(13, 26):
        mats, dimW, dimQ, _ = build_theorem1_rep_matrices(n)
        assert len(mats[0]) == n + 15
        assert dimW == n + 16 and dimQ == n + 14
    print("[PASS] Theorem 1 (exact Q matrices): faithful nilpotent (n+15)-dim rep Phi_bar_n verified for ALL 13 <= n <= 25")

    verify_theorem2()
    print("[PASS] Theorem 2: faithful nilpotent n-dim rep of w_n verified for ALL 3 <= n <= 25")

    verify_theorem3_symbolic()
    print("[PASS] Theorem 3: w^T M_0 = 0, w^T b = 1200 lam(lam+1)(lam+2)(s^2+s+6), M_0 v_gauge = 0, and exact 7x7 minor verified over Q[lam, s]")

    print("ZERO_FLOAT_ALL_PASS")


if __name__ == "__main__":
    main()
