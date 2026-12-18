"""Parse real numerical cells from paper/main.tex and verify digit-for-digit parity
against Layer 1 (certificates_exact.json) and Layer 2 (hp_results.json), plus
branding, dash-hygiene, and axiom-phrasing guards.
"""

from __future__ import annotations

import json
import re
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEX_PATH = ROOT / "paper" / "main.tex"
EXACT_PATH = ROOT / "verify" / "certificates_exact.json"
HP_PATH = ROOT / "verify" / "hp_results.json"


def round_sig(val_str: str, sig: int = 10) -> str:
    d = Decimal(val_str)
    if d == 0:
        return "0"
    # Format with exact significant figures using HALF_UP
    sign = "-" if d < 0 else ""
    d_abs = abs(d)
    exp = d_abs.adjusted()
    q = Decimal(10) ** (exp - sig + 1)
    r = d_abs.quantize(q, rounding=ROUND_HALF_UP)
    # Fixed decimal representation without scientific notation
    s = format(r, "f")
    return sign + s


def extract_table_body(tex: str, label: str) -> list[list[str]]:
    m = re.search(
        r"\\label\{" + re.escape(label) + r"\}.*?\\midrule(.*?)\\bottomrule",
        tex,
        flags=re.S,
    )
    assert m is not None, f"Table {label} not found in main.tex"
    body = m.group(1)
    rows: list[list[str]] = []
    for raw_line in body.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("\\midrule") or line.startswith("%"):
            continue
        if line.endswith(r"\\"):
            line = line[:-2].strip()
        cells = [c.strip() for c in line.split("&")]
        if len(cells) >= 2:
            rows.append(cells)
    return rows


def strip_math(cell: str) -> str:
    return cell.strip().strip("$").strip()


def main() -> None:
    tex = TEX_PATH.read_text(encoding="utf-8")
    exact = json.loads(EXACT_PATH.read_text(encoding="utf-8"))
    hp = json.loads(HP_PATH.read_text(encoding="utf-8"))

    # 1. Branding & typography guards
    assert r"\author{Lluis Eriksson}" in tex, "Canonical author missing"
    assert "Lluís" not in tex and r"Llu\'is" not in tex, "Accented author name found"
    for forbidden in ("--", "—", "–"):
        assert forbidden not in tex, f"Forbidden dash {forbidden!r} found in main.tex"
    lower_tex = tex.lower()
    assert "axiom-free" not in lower_tex and "no axioms" not in lower_tex, (
        "Forbidden axiom-free phrasing found in main.tex"
    )
    assert tex.count(r"\documentclass") == 1

    # 2. Parse Table 1 (tab:all_even_N) real cells
    t1_rows = extract_table_body(tex, "tab:all_even_N")
    assert len(t1_rows) == 5, f"Expected 5 rows in Table 1, got {len(t1_rows)}"
    for row in t1_rows:
        n_str = strip_math(row[0])
        N = int(n_str)
        b_cell = strip_math(row[1])
        dim_cell = int(strip_math(row[2]))
        rk_cell = int(strip_math(row[3]))
        coh_cell = strip_math(row[5])
        lam_cell = strip_math(row[6])

        assert dim_cell == N * (N - 1) // 2, f"dim mismatch at N={N}"
        assert rk_cell == (N - 1) * (N - 2) // 2, f"rank mismatch at N={N}"

        hp_row = hp["all_even_N"][str(N)]
        assert b_cell == round_sig(hp_row["b_crit"], 10), (
            f"b_crit mismatch at N={N}: {b_cell} vs {round_sig(hp_row['b_crit'], 10)}"
        )
        assert coh_cell == round_sig(hp_row["coh_ratio"], 10), (
            f"coh_ratio mismatch at N={N}: {coh_cell} vs {round_sig(hp_row['coh_ratio'], 10)}"
        )
        assert lam_cell == round_sig(hp_row["lam_minus_2x2"], 10), (
            f"lam_minus mismatch at N={N}: {lam_cell} vs {round_sig(hp_row['lam_minus_2x2'], 10)}"
        )

    # 3. Parse Table 2 (tab:n4_summary) real cells
    t2_rows = extract_table_body(tex, "tab:n4_summary")
    assert len(t2_rows) == 11, f"Expected 11 rows in Table 2, got {len(t2_rows)}"
    expected_t2_decimals = [
        round_sig(hp["W4_expectations"]["1/4"]["expectation"], 10),
        round_sig(hp["W4_expectations"]["1/2"]["expectation"], 10),
        round_sig(hp["W4_expectations"]["3/4"]["expectation"], 10),
        round_sig(hp["W4_expectations"]["9/10"]["expectation"], 10),
        "0.7500000000",
        round_sig(hp["rank3_gme"]["eleven_twelfths"], 10),
        round_sig(hp["rank3_gme"]["sqrt_13_18"], 10),
        round_sig(hp["rank3_gme"]["p_star_4_39"], 10),
        round_sig(hp["rank3_gme"]["ppt_min_eigs"]["1:234"], 10),
        round_sig(hp["rank3_gme"]["ppt_min_eigs"]["12:34"], 10),
        round_sig(hp["rank3_gme"]["ppt_min_eigs"]["4:123"], 10),
    ]
    for idx, (row, exp_dec) in enumerate(zip(t2_rows, expected_t2_decimals)):
        got_dec = strip_math(row[3])
        assert got_dec == exp_dec, f"Table 2 row {idx} mismatch: {got_dec} != {exp_dec}"

    # 4. Cross-check Layer 1 exact metadata referenced in Table 3
    assert exact["ast_audit"] == [0, 0, 0]
    assert len(exact["certificates"]) == 5
    c2 = exact["certificates"][1]["results"]
    assert c2["N=4"]["total_pauli_strings"] == 81
    assert c2["N=6"]["total_pauli_strings"] == 729
    assert c2["N=8"]["total_pauli_strings"] == 6561
    c3 = exact["certificates"][2]
    assert c3["pauli_term_count"] == 14
    assert c3["lmin_odd"] == "-4"
    c4 = exact["certificates"][3]
    assert c4["white_noise_threshold_p_star"] == "4/39"

    print("TEX_PARITY_ALL_PASS")


if __name__ == "__main__":
    main()
