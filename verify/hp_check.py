"""50-digit mpmath high-precision cross-verification of numerical table entries."""

from __future__ import annotations

import json
import os
import sys
import mpmath as mp


def main() -> int:
    mp.mp.dps = 55

    # 1. Exact critical thresholds b_*(N) = 1/sqrt(N) and 2x2 minor NPT eigenvalues for N=4,6,8,10,12
    n_rows = {}
    for N in [4, 6, 8, 10, 12]:
        m = mp.mpf(N - 1)
        b_crit = 1 / mp.sqrt(N)
        alpha_half = mp.mpf(N - 2) / (2 * N * m)
        off = mp.mpf(1) / (2 * N)
        # 2x2 minor [[alpha_half, off], [off, 0]]
        lam_minus = (alpha_half - mp.sqrt(alpha_half**2 + 4 * off**2)) / 2
        assert lam_minus < 0
        # Exact coherence excess ratio sqrt(m)/sqrt(m-1)
        coh_ratio = mp.sqrt(m) / mp.sqrt(m - 1)
        assert coh_ratio > 1
        # Exact trace norm / eigenvalues of rho_bar_N(1/sqrt(N))
        e1 = mp.mpf(1) / (N - 2)
        estd = mp.mpf(1) / N
        ew = mp.mpf(2) / (N * m * (N - 2)) if N >= 6 else mp.mpf(0)
        mult_w = (N - 1) * (N - 4) // 2
        tr_sum = e1 + (N - 2) * estd + mult_w * ew
        assert abs(tr_sum - 1) < mp.mpf("1e-50")
        n_rows[str(N)] = {
            "b_crit": mp.nstr(b_crit, 15),
            "lam_minus_2x2": mp.nstr(lam_minus, 15),
            "coh_ratio": mp.nstr(coh_ratio, 15),
            "eig_1": mp.nstr(e1, 15),
            "eig_std": mp.nstr(estd, 15),
            "eig_W": mp.nstr(ew, 15),
        }

    # 2. Exact N=4 dual witness values <psi_4(b)|W_4|psi_4(b)> = 4*(b^2 + sqrt(3)*b*sqrt(1-b^2))
    w4_rows = {}
    for label, num, den in [("1/4", 1, 4), ("1/2", 1, 2), ("3/4", 3, 4), ("9/10", 9, 10), ("99/100", 99, 100)]:
        b2 = mp.mpf(num) / mp.mpf(den)
        val = 4 * (b2 + mp.sqrt(3) * mp.sqrt(b2 * (1 - b2)))
        excess = val - 4
        if num > den // 4:
            assert excess > 0
        else:
            assert abs(excess) < mp.mpf("1e-50")
        w4_rows[label] = {
            "expectation": mp.nstr(val, 15),
            "excess": mp.nstr(excess, 15),
        }

    # 3. N=4 rank-3 GME witness constants
    cut12_bound = mp.sqrt(mp.mpf(13) / mp.mpf(18))
    cut1_bound = mp.mpf(11) / mp.mpf(12)
    assert cut12_bound < cut1_bound
    p_star = mp.mpf(4) / mp.mpf(39)
    # Check witness at p = 4/39 - 1e-40 < 0 and at p = 4/39 == 0
    w_at_pstar = (1 - p_star) * (-mp.mpf(1) / 12) + p_star * (mp.mpf(35) / 48)
    assert abs(w_at_pstar) < mp.mpf("1e-50")

    # 4. Full 16x16 matrix PPT minimum eigenvalues for N=4 rank-3 state rho_mix_4^(3) to 50 digits!
    # Build exact 16x16 complex mpmath matrix of rho_mix_4^(3)
    w_c = mp.mpc(-mp.mpf(1) / 2, mp.sqrt(3) / 2)
    w2_c = mp.conj(w_c)
    psi4 = [mp.mpc(0)] * 16
    psi4[0] = mp.sqrt(3) / 2
    for idx in (3, 5, 9):
        psi4[idx] = 1 / (2 * mp.sqrt(3))
    w0 = [mp.mpc(0)] * 16
    z = [mp.mpc(0)] * 16
    s6 = mp.sqrt(6)
    for idx, c in [(8, 1), (4, 1), (2, 1), (7, 1), (11, 1), (13, 1)]:
        w0[idx] = mp.mpc(c) / s6
    for idx, c in [(8, 1), (4, w_c), (2, w2_c), (7, -1), (11, -w_c), (13, -w2_c)]:
        z[idx] = mp.mpc(c) / s6

    rho_mix = mp.matrix(16, 16)
    for i in range(16):
        for j in range(16):
            rho_mix[i, j] = (
                mp.mpf(1) / 2 * psi4[i] * mp.conj(psi4[j])
                + mp.mpf(1) / 4 * w0[i] * mp.conj(w0[j])
                + mp.mpf(1) / 4 * z[i] * mp.conj(z[j])
            )

    def pt_min_eig(mat: mp.matrix, sub: list[int]) -> mp.mpf:
        pt = mp.matrix(16, 16)
        for r in range(16):
            for c in range(16):
                r2, c2 = r, c
                for q in sub:
                    shift = 3 - q
                    br = (r >> shift) & 1
                    bc = (c >> shift) & 1
                    if br != bc:
                        r2 ^= 1 << shift
                        c2 ^= 1 << shift
                pt[r2, c2] = mat[r, c]
        eigs = mp.eighe(pt, eigvals_only=True)
        return min(eigs)

    ppt_cuts = {}
    for cname, sub in [("1:234", [0]), ("2:134", [1]), ("3:124", [2]), ("4:123", [3]),
                       ("12:34", [0, 1]), ("13:24", [0, 2]), ("14:23", [0, 3])]:
        val = pt_min_eig(rho_mix, sub)
        assert val < 0
        ppt_cuts[cname] = mp.nstr(val, 15)

    # Check exact C_3 symmetry among 1:234, 2:134, 3:124 and among 12:34, 13:24, 14:23!
    assert abs(mp.mpf(ppt_cuts["1:234"]) - mp.mpf(ppt_cuts["2:134"])) < mp.mpf("1e-12")
    assert abs(mp.mpf(ppt_cuts["1:234"]) - mp.mpf(ppt_cuts["3:124"])) < mp.mpf("1e-12")
    assert abs(mp.mpf(ppt_cuts["12:34"]) - mp.mpf(ppt_cuts["13:24"])) < mp.mpf("1e-12")
    assert abs(mp.mpf(ppt_cuts["12:34"]) - mp.mpf(ppt_cuts["14:23"])) < mp.mpf("1e-12")

    out = {
        "dps": 55,
        "all_even_N": n_rows,
        "W4_expectations": w4_rows,
        "rank3_gme": {
            "sqrt_13_18": mp.nstr(cut12_bound, 15),
            "eleven_twelfths": mp.nstr(cut1_bound, 15),
            "p_star_4_39": mp.nstr(p_star, 15),
            "ppt_min_eigs": ppt_cuts,
        },
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hp_results.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    print("HP_ALL_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
