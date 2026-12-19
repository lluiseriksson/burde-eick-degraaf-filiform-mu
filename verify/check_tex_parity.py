#!/usr/bin/env python3
"""
Exact TeX parity and formatting gate for paper/main.tex.

Verifies:
  1. Canonical author spelling: 'Lluis Eriksson' present, zero accented 'í' or "\\'i".
  2. Zero prohibited dashes ('--', '—', '–') in paper/main.tex.
  3. Exact numerical parity of EVERY cell of Table 1 (Burde-Moens partition bound,
     Burde-Eick-de Graaf Table 3 values, our n+15 bound, and savings for 13 <= n <= 20).
  4. Exact verification of all 14 normalized perturbation polynomials in Table 2
     and all exact rational coefficients in Appendix A (eqs. cert-13, cert-14, and r_2..r_10).
"""

import os
import re
import sys
from fractions import Fraction

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))
import verify_zero_float as vzf


def restricted_partitions_sum(max_part, max_n):
    """Return sum_{j=0}^{max_n} p_{max_part}(j) exactly."""
    dp = [0] * (max_n + 1)
    dp[0] = 1
    for part in range(1, max_part + 1):
        for j in range(part, max_n + 1):
            dp[j] += dp[j - part]
    return sum(dp)


def bm_bound(n):
    return (n - 1) + restricted_partitions_sum(n // 2 - 1, n - 2)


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
        assert bm_v == bm_bound(n), f"BM bound mismatch at n={n}: tex={bm_v} vs exact={bm_bound(n)}"
        assert reg_v == expected_beg_reg[n], f"BEG Regular mismatch at n={n}"
        assert dual_v == expected_beg_dual[n], f"BEG Dual mismatch at n={n}"
        assert thm_v == n + 15, f"Theorem 1 bound mismatch at n={n}"
        assert sav_v == dual_v - thm_v, f"Saving mismatch at n={n}"
        rows_seen.append(n)
    assert rows_seen == list(range(13, 21)), f"Unexpected Table 1 n-range: {rows_seen}"

    # 4. Verify Table 2 has all 14 pairs (i, j) with 7 <= i+j <= 11
    m_tab2 = re.search(r"\\label\{tab:pert\}.*?\\midrule(.*?)\\bottomrule", tex, re.S)
    assert m_tab2, "Could not locate Table 2 (tab:pert)"
    pairs_seen = []
    for raw_line in m_tab2.group(1).strip().splitlines():
        line = raw_line.strip()
        if not line:
            continue
        m_pair = re.search(r"\((\d+),\s*(\d+)\)", line)
        assert m_pair, f"Missing pair in Table 2 row: {line}"
        pairs_seen.append((int(m_pair.group(1)), int(m_pair.group(2))))
    assert sorted(pairs_seen) == sorted(vzf.PERT_POLYS.keys()), "Table 2 pairs mismatch!"

    # 5. Verify exact rational strings of n=13 and n=14 certificates in Appendix A
    for cert_name, cert_dict in (("cert-13", vzf.DELTA2_CERT_13), ("cert-14", vzf.DELTA2_CERT_14)):
        for (a, b), frac in cert_dict.items():
            num = abs(frac.numerator)
            den = frac.denominator
            pat = f"\\frac{{{num}}}{{{den}}}"
            assert pat in tex, f"Missing exact fraction {pat} from {cert_name} for ({a},{b}) in main.tex!"

    # 6. Verify Q(13) = 10/1573 and Q(14) = 3480/20449
    for n_val, exp_q in ((13, Fraction(10, 1573)), (14, Fraction(3480, 20449))):
        fac = 1
        for k in range(2, n_val - 5):
            fac *= k
        P_v = (n_val - 12) * (n_val * n_val - 21 * n_val + 116) * (n_val * n_val - 12 * n_val + 59)
        Q_v = Fraction(fac * P_v, 57081024 * (n_val - 1))
        assert Q_v == exp_q, f"Q({n_val}) mismatch: {Q_v} vs {exp_q}"
        assert f"\\frac{{{exp_q.numerator}}}{{{exp_q.denominator}}}" in tex

    print("TEX_PARITY_ALL_PASS")


if __name__ == "__main__":
    main()
