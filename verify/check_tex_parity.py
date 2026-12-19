#!/usr/bin/env python3
"""
Exact TeX parity and formatting gate for paper/main.tex.

Verifies:
  1. Canonical author spelling: 'Lluis Eriksson' present, zero accented 'í' or "\\'i".
  2. Zero prohibited dashes ('--', '—', '–') in paper/main.tex.
  3. Exact numerical parity of EVERY cell of Table 1 (stronger Burde-Moens Prop. 4.5
     partition bound ceil(n/2) + sum p_{floor(n/2)-1}(j), Burde-Eick-de Graaf Table 3
     Regular and Dual/Quotient values, our n+15 bound, and savings for 13 <= n <= 20).
  4. Exact symbolic polynomial parity of ALL 14 perturbation polynomials in Table 2
     (parsed directly from main.tex and evaluated across 7 integer points vs PERT_POLYS).
  5. Exact symbolic parity of ALL 9 rail coefficients r_2..r_10 in Appendix A.1,
     all exact signed rational fractions in Appendix A.2 (cert-13 and cert-14),
     and all 8 bivariate polynomials w_0..w_7 in Appendix A.3!
"""

import os
import re
import sys
from fractions import Fraction

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))
import verify_zero_float as vzf


def restricted_partitions_sum(max_part, max_n):
    dp = [0] * (max_n + 1)
    dp[0] = 1
    for part in range(1, max_part + 1):
        for j in range(part, max_n + 1):
            dp[j] += dp[j - part]
    return sum(dp)


def bm_prop45_bound(n):
    beta = (n + 1) // 2  # ceil(n/2)
    return beta + restricted_partitions_sum(n // 2 - 1, n - 2)


def latex_expr_to_py(s):
    """Convert a simple LaTeX polynomial/rational expression in n, lam, s to a Python Fraction expression."""
    s = s.replace(r"\bigl", "").replace(r"\bigr", "").replace(r"\,", "").replace(r"\qquad", "")
    s = s.replace(r"\lambda", "lam").replace("$", "").replace("&", "").replace("\n", " ")
    s = s.replace(r"\nonumber", "").replace(r"\\", "")
    s = re.sub(r"\\label\{[^}]*\}", "", s)
    # Replace \frac{A}{B} -> ((A)/(B))
    while r"\frac{" in s:
        idx = s.index(r"\frac{")
        # parse first brace group
        i = idx + 6
        depth = 1
        while depth > 0:
            if s[i] == "{":
                depth += 1
            elif s[i] == "}":
                depth -= 1
            i += 1
        num = s[idx + 6 : i - 1]
        assert s[i] == "{", f"Expected '{{' after \\frac numerator in {s[idx:idx+30]}"
        j = i + 1
        depth = 1
        while depth > 0:
            if s[j] == "{":
                depth += 1
            elif s[j] == "}":
                depth -= 1
            j += 1
        den = s[i + 1 : j - 1]
        s = s[:idx] + f"(({num})/({den}))" + s[j:]
    s = s.replace("^", "**")
    # Insert explicit '*' for implicit multiplication:
    # digit followed by letter or '(', ')' followed by '(' or letter, 'lam' followed by 's', etc.
    s = re.sub(r"(\d)\s*(lam|n|s|\()", r"\1*\2", s)
    s = re.sub(r"(\))\s*(lam|n|s|\(|\d)", r"\1*\2", s)
    s = re.sub(r"\b(lam|n|s)\s*\(", r"\1*(", s)
    s = re.sub(r"\blam\s+s\b", "lam*s", s)
    s = re.sub(r"\blam(\*\*\d+)\s+s\b", r"lam\1*s", s)
    return s.strip()


def eval_py_frac(expr, env):
    # Replace integer literals with Fraction(k) to stay 100% exact
    safe_env = {"Fraction": Fraction}
    safe_env.update({k: Fraction(v) for k, v in env.items()})
    expr_f = re.sub(r"(?<![A-Za-z_])(\d+)(?![A-Za-z_])", r"Fraction(\1)", expr)
    return eval(expr_f, {"__builtins__": {}}, safe_env)


def main():
    tex_path = os.path.join(REPO_ROOT, "paper", "main.tex")
    with open(tex_path, "r", encoding="utf-8") as fh:
        tex = fh.read()

    # 1. Canonical author name check
    assert "Lluis Eriksson" in tex, "Missing canonical author 'Lluis Eriksson'"
    assert "Lluís" not in tex and r"Llu\'is" not in tex and r"Llu\'\i s" not in tex, "Accented author found!"

    # 2. Zero prohibited dashes (--, em-dash, en-dash) anywhere in paper/main.tex
    assert "\u2014" not in tex, "Em-dash found in main.tex!"
    assert "\u2013" not in tex, "En-dash found in main.tex!"
    for lineno, line in enumerate(tex.splitlines(), 1):
        code = line.split("%", 1)[0]
        assert "--" not in code, f"Double-hyphen '--' found on line {lineno}: {line}"

    # 3. Parse EVERY row of Table 1 (\label{tab:comparison}) and verify exact values!
    m_tab1 = re.search(r"\\label\{tab:comparison\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert m_tab1, "Could not locate Table 1 (tab:comparison)"
    expected_beg_reg = {13: 85, 14: 105, 15: 145, 16: 185, 17: 256, 18: 316, 19: 433, 20: 538}
    expected_beg_dual = {13: 43, 14: 53, 15: 64, 16: 77, 17: 94, 18: 111, 19: 134, 20: 158}
    rows_seen = []
    for raw_line in m_tab1.group(1).strip().splitlines():
        line = raw_line.strip()
        if not line:
            continue
        assert line.endswith(r"\\"), f"Unexpected Table 1 row: {line}"
        cells = [int(c.strip()) for c in line[:-2].split("&")]
        assert len(cells) == 6, f"Expected 6 columns in Table 1: {cells}"
        n, bm_v, reg_v, dual_v, thm_v, sav_v = cells
        assert bm_v == bm_prop45_bound(n), f"BM Prop. 4.5 bound mismatch at n={n}: tex={bm_v} vs exact={bm_prop45_bound(n)}"
        assert reg_v == expected_beg_reg[n], f"BEG Regular mismatch at n={n}"
        assert dual_v == expected_beg_dual[n], f"BEG Dual mismatch at n={n}"
        assert thm_v == n + 15, f"Theorem 1.1 bound mismatch at n={n}"
        assert sav_v == dual_v - thm_v, f"Saving mismatch at n={n}"
        rows_seen.append(n)
    assert rows_seen == list(range(13, 21)), f"Unexpected Table 1 n-range: {rows_seen}"

    # 4. Parse and verify ALL 14 normalized perturbation polynomials in Table 2 symbolically!
    m_tab2 = re.search(r"\\label\{tab:pert\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert m_tab2, "Could not locate Table 2 (tab:pert)"
    pairs_seen = []
    for raw_line in m_tab2.group(1).strip().splitlines():
        line = raw_line.strip()
        if not line:
            continue
        cols = [c.strip() for c in line.rstrip("\\").split("&")]
        assert len(cols) == 3
        m_pair = re.search(r"\((\d+),\s*(\d+)\)", cols[1])
        pair = (int(m_pair.group(1)), int(m_pair.group(2)))
        pairs_seen.append(pair)
        py_expr = latex_expr_to_py(cols[2])
        for n_val in (13, 14, 15, 16, 17, 18, 20):
            got = eval_py_frac(py_expr, {"n": n_val})
            exp = vzf.p1_eval(vzf.PERT_POLYS[pair], n_val)
            assert got == exp, f"Table 2 poly mismatch for {pair} at n={n_val}: {got} vs {exp}"
    assert sorted(pairs_seen) == sorted(vzf.PERT_POLYS.keys()), "Table 2 pairs mismatch!"

    # 5. Parse and verify ALL 9 rail coefficients r_2..r_10 in Appendix A.1!
    P_poly = vzf.p1_mul(
        vzf.p1_from_coeffs([-12, 1]),
        vzf.p1_mul(vzf.p1_from_coeffs([116, -21, 1]), vzf.p1_from_coeffs([59, -12, 1])),
    )
    Q_num = vzf.p1_scale(P_poly, Fraction(1, 57081024))
    c210_num = vzf.p1_scale(vzf.p1_from_coeffs([293096, -914949, 24750, 66914, -830, -1205]), Fraction(1, 285405120))
    nm1 = vzf.p1_from_coeffs([-1, 1])

    def act_poly(k, vec):
        out = {}
        for (a, b), poly in vec.items():
            for p, coeff in vzf.witt_act_pair(k, a, b).items():
                out[p] = vzf.p1_add(out.get(p, {}), poly, Fraction(coeff))
                if not out[p]:
                    del out[p]
        return out

    eta = {1: {}}
    eta[2] = {
        (2, 10): c210_num,
        (3, 9): vzf.p1_scale(Q_num, Fraction(-32)),
        (4, 8): vzf.p1_scale(Q_num, Fraction(56)),
        (5, 7): vzf.p1_scale(Q_num, Fraction(544, 5)),
        (6, 6): vzf.p1_scale(Q_num, Fraction(-137)),
    }
    for k in range(2, 10):
        a1 = act_poly(1, eta[k])
        jp = 11 - k
        if 2 <= jp <= 9 and jp != k:
            sgn = Fraction(1) if k < jp else Fraction(-1)
            pval = vzf.p1_mul(nm1, vzf.p1_scale(vzf.PERT_POLYS[(min(k, jp), max(k, jp))], sgn))
            p = (2, jp) if 2 <= jp else (jp, 2)
            a1[p] = vzf.p1_add(a1.get(p, {}), pval)
            if not a1[p]:
                del a1[p]
        eta[k + 1] = {p: vzf.p1_scale(poly, Fraction(1, k - 1)) for p, poly in a1.items() if poly}

    for k in range(2, 11):
        m_rk = re.search(rf"\\frac\{{r_\{{{k}\}}\(n\)\}}\{{\(n-6\)!\}}\s*&=\s*(.*?)(?:\\\\|\\end\{{align\*\}})", tex, re.S)
        if not m_rk:
            m_rk = re.search(rf"\\frac\{{r_{k}\(n\)\}}\{{\(n-6\)!\}}\s*&=\s*(.*?)(?:\\\\|\\end\{{align\*\}})", tex, re.S)
        assert m_rk, f"Could not find r_{k}(n) in Appendix A.1"
        rhs_py = latex_expr_to_py(m_rk.group(1)).rstrip(",. ")
        pair_k = (2, 12 - k)
        for n_val in (13, 14, 15, 16, 17, 18, 20):
            got = eval_py_frac(rhs_py, {"n": n_val})
            exp = vzf.p1_eval(eta[k][pair_k], n_val) / Fraction(n_val - 1)
            assert got == exp, f"Appendix A.1 r_{k}(n) mismatch at n={n_val}: {got} vs {exp}"

    # 6. Verify exact signed rational certificates for n = 13 and n = 14 in Appendix A.2!
    for label_eq, cert_dict in ((r"\label{eq:cert-13}", vzf.DELTA2_CERT_13), (r"\label{eq:cert-14}", vzf.DELTA2_CERT_14)):
        m_eq = re.search(r"\\delta_\{(?:13|14)\}\(v_2\)\s*&=(.*?)" + re.escape(label_eq), tex, re.S)
        assert m_eq, f"Missing equation {label_eq}"
        body = m_eq.group(1)
        for (a, b), frac in cert_dict.items():
            sgn = "-" if frac < 0 else ""
            num = abs(frac.numerator)
            den = frac.denominator
            if a == b:
                pat = (r"-\s*" if frac < 0 else r"(?:^|\+\s*|\s)") + rf"\\frac\{{{num}\}}\{{{den}\}}\s*\(v_{a}\^\*\)\^2"
            else:
                b_pat = str(b) if b < 10 else rf"\{{{b}\}}"
                pat = (r"-\s*" if frac < 0 else r"(?:^|\+\s*|\s)") + rf"\\frac\{{{num}\}}\{{{den}\}}\s*v_{a}\^\*\s*v_{b_pat}\^\*"
            assert re.search(pat, body), f"Missing exact signed term {sgn}{num}/{den} for ({a},{b}) in {label_eq}"

    # 7. Parse and verify ALL 8 bivariate polynomials w_0..w_7 in Appendix A.3!
    w_exact = vzf.build_w_poly_vector()
    m_wblk = re.search(r"w_0\s*&=(.*?)\\end\{align\}", tex, re.S)
    assert m_wblk, "Could not locate w_0..w_7 block in Appendix A.3"
    w_text = "w_0 &=" + m_wblk.group(1)
    for idx in range(8):
        nxt = rf"w_{idx+1}\s*&=" if idx < 7 else r"$"
        m_wi = re.search(rf"w_{idx}\s*&=(.*?)(?={nxt})", w_text, re.S)
        assert m_wi, f"Could not parse w_{idx}"
        rhs_py = latex_expr_to_py(m_wi.group(1)).rstrip(",. ")
        for lv, sv in ((0, 2), (1, 3), (-2, 5), (3, -1), (7, 4), (-5, 2)):
            got = eval_py_frac(rhs_py, {"lam": lv, "s": sv})
            exp = sum(v * (Fraction(lv) ** i) * (Fraction(sv) ** j) for (i, j), v in w_exact[idx].items())
            assert got == exp, f"Appendix A.3 w_{idx} mismatch at ({lv},{sv}): {got} vs {exp}"

    # 8. Verify Q(13) = 10/1573 and Q(14) = 3480/20449
    for n_val, exp_q in ((13, Fraction(10, 1573)), (14, Fraction(3480, 20449))):
        fac = 1
        for k in range(2, n_val - 5):
            fac *= k
        P_v = (n_val - 12) * (n_val * n_val - 21 * n_val + 116) * (n_val * n_val - 12 * n_val + 59)
        Q_v = Fraction(fac * P_v, 57081024 * (n_val - 1))
        assert Q_v == exp_q
        assert f"\\frac{{{exp_q.numerator}}}{{{exp_q.denominator}}}" in tex

    print("TEX_PARITY_ALL_PASS")


if __name__ == "__main__":
    main()
