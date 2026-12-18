"""Adversarial and regression pytest suite for even-N anti-state resolution."""

from __future__ import annotations

import itertools
import json
import os
import subprocess
import sys
from fractions import Fraction

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))

import verify_zero_float as vzf  # noqa: E402


def test_zero_float_ast_audit() -> None:
    assert vzf.self_ast_audit() == (0, 0, 0)


def test_all_five_exact_certificates() -> None:
    c1 = vzf.cert_c1_all_even_n_irrep_positivity()
    c2 = vzf.cert_c2_exact_pauli_cancellation()
    c3 = vzf.cert_c3_n4_dual_witness()
    c4 = vzf.cert_c4_n4_rank2_and_rank3_gme()
    c5 = vzf.cert_c5_all_even_n_npt_and_gme_margin()
    for c in (c1, c2, c3, c4, c5):
        assert c["status"] == "PASS"


def test_hp_check_passes() -> None:
    res = subprocess.run(
        [sys.executable, os.path.join(REPO_ROOT, "verify", "hp_check.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "HP_ALL_PASS" in res.stdout
    with open(os.path.join(REPO_ROOT, "verify", "hp_results.json"), encoding="utf-8") as fh:
        data = json.load(fh)
    assert data["dps"] >= 50


def test_negative_control_above_threshold_breaks_psd() -> None:
    """Adversarial control: for u = N*b^2 > 1, irrep-std determinant turns negative."""
    for N in (4, 6, 8, 10):
        u = Fraction(1001, 1000)
        num = (1 - u) * (4 * (N - 2) ** 2 - (N * N - 5 * N + 8) * u)
        assert num < 0, f"Expected negative std determinant above threshold for N={N}"


def test_negative_control_w4_witness_strict_above_quarter() -> None:
    """Adversarial control: for b^2 in (1/4, 1), 3*b^2*(1-b^2) > (1-b^2)^2 strictly."""
    for num, den in [(251, 1000), (1, 2), (3, 4), (999, 1000)]:
        b2 = Fraction(num, den)
        assert 3 * b2 * (1 - b2) > (1 - b2) ** 2


def test_negative_control_perturbed_antistate_fails_pauli_cancellation() -> None:
    """Adversarial control: perturbing one off-diagonal entry breaks exact cancellation."""
    psi_dm = vzf.build_psi_dm_exact(4)
    anti_dm = vzf.build_antistate_v1v3_exact(4)
    anti_dm[(8, 4)] += Fraction(1, 1000)
    anti_dm[(4, 8)] += Fraction(1, 1000)
    tp = vzf.exact_pauli_expectation_rational(psi_dm, 4, (0, 0, 2, 2))
    ta = vzf.exact_pauli_expectation_rational(anti_dm, 4, (0, 0, 2, 2))
    assert tp + ta == Fraction(1, 500)
    assert tp + ta != 0


def test_negative_control_wrong_phase_z_variant_fails_cancellation() -> None:
    """Adversarial control: swapping omega <-> omega^2 on V_3 breaks 1-Y/3-Y cancellation."""
    one = vzf.Cyclo3(1, 0)
    w = vzf.Cyclo3(0, 1)
    w2 = vzf.Cyclo3(-1, -1)
    w0_raw = {8: one, 4: one, 2: one, 7: one, 11: one, 13: one}
    z_bad = {8: one, 4: w, 2: w2, 7: -one, 11: -w2, 13: -w}
    rho_bad = {}
    for r in w0_raw:
        for c in w0_raw:
            val = (w0_raw[r] * w0_raw[c].conj() + z_bad[r] * z_bad[c].conj()).scale(
                Fraction(1, 12)
            )
            if not val.is_zero():
                rho_bad[(r, c)] = val
    c1 = vzf.Cyclo12(vzf.Cyclo3(1, 0), vzf.Cyclo3(0, 0))
    cm1 = vzf.Cyclo12(vzf.Cyclo3(-1, 0), vzf.Cyclo3(0, 0))
    ci = vzf.Cyclo12(vzf.Cyclo3(0, 0), vzf.Cyclo3(1, 0))
    cmi = vzf.Cyclo12(vzf.Cyclo3(0, 0), vzf.Cyclo3(-1, 0))
    p_tup = (0, 1, 2, 2)
    mask = 0b1100
    tot = vzf.Cyclo12()
    for (r, c), rho_rc in rho_bad.items():
        if (c ^ mask) != r:
            continue
        coeff = c1
        for q, p in enumerate(p_tup):
            bit = (c >> (3 - q)) & 1
            if p == 2 and bit == 1:
                coeff = coeff * cm1
            elif p == 1:
                coeff = coeff * (cmi if bit == 1 else ci)
        tot = tot + vzf.Cyclo12(rho_rc, vzf.Cyclo3(0, 0)) * coeff
    assert not tot.is_zero()


def test_negative_control_pure_antistate_pigeonhole_exhaustive() -> None:
    """Adversarial control: verify no sign/support pattern in {0,1}^6 satisfies pure N=4 equations."""
    for bits in itertools.product((0, 1), repeat=6):
        u1, u2, u3, v1, v2, v3 = bits
        if u1 * v1 != 0 or u2 * v2 != 0 or u3 * v3 != 0:
            continue
        s1 = u2 * v3 + u3 * v2
        s2 = u1 * v3 + u3 * v1
        s3 = u1 * v2 + u2 * v1
        assert min(s1, s2, s3) == 0


def test_negative_control_gme_white_noise_above_threshold() -> None:
    """Adversarial control: above p* = 4/39, Tr(W_GME * rho_p) becomes strictly positive."""
    p_above = Fraction(4, 39) + Fraction(1, 1000)
    val = (1 - p_above) * Fraction(-1, 12) + p_above * Fraction(35, 48)
    assert val > 0
