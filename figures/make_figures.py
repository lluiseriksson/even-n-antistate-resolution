"""Generate publication-quality vector figures using mpmath exact evaluations."""

from __future__ import annotations

import os
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_fig1(out_dir: str) -> None:
    mp.mp.dps = 50
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel A: N = 4 exact phase diagram across b^2 in (0, 1)
    xs = [mp.mpf(k) / mp.mpf(400) for k in range(1, 400)]
    ys = [4 * (u + mp.sqrt(3) * mp.sqrt(u * (1 - u))) for u in xs]
    xf = [float(u) for u in xs]
    yf = [float(y) for y in ys]

    ax1.axvspan(0.0, 0.25, color="#d8f0df", alpha=0.75, label=r"Anti-state exists ($0 < b^2 \leq 1/4$)")
    ax1.axvspan(0.25, 1.0, color="#fbe4e6", alpha=0.65, label=r"No anti-state ($1/4 < b^2 < 1$)")
    ax1.plot(xf, yf, color="#1d3557", linewidth=2.2, label=r"$\langle\psi_4(b)|\mathcal{W}_4|\psi_4(b)\rangle$")
    ax1.axhline(4.0, color="#c1121f", linestyle="--", linewidth=1.6, label=r"Odd-parity floor $-\lambda_{\min}(\mathcal{W}_4|_{\mathcal{H}_{\mathrm{odd}}}) = 4$")
    ax1.axvline(0.25, color="#2a9d8f", linestyle=":", linewidth=1.6)
    ax1.scatter([0.25, 0.75], [4.0, 6.0], color=["#2a9d8f", "#c1121f"], zorder=5, s=46)
    ax1.annotate(
        r"Critical $b^2 = 1/4$" + "\n(rank-2 anti-state)",
        xy=(0.25, 4.0), xytext=(0.06, 5.15),
        fontsize=8.5, arrowprops=dict(arrowstyle="->", color="#2a9d8f", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#2a9d8f", alpha=0.9),
    )
    ax1.annotate(
        r"$|\mathcal{W}_4\rangle$ ($b^2 = 3/4$, val $= 6$)",
        xy=(0.75, 6.0), xytext=(0.39, 6.26),
        fontsize=8.5, arrowprops=dict(arrowstyle="->", color="#c1121f", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#c1121f", alpha=0.9),
    )
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 6.85)
    ax1.set_xlabel(r"Entanglement weight $b^2$", fontsize=10)
    ax1.set_ylabel(r"Witness expectation $\langle\psi_4(b)|\mathcal{W}_4|\psi_4(b)\rangle$", fontsize=10)
    ax1.set_title(r"(a) Exact $N=4$ Phase Boundary via $W_4$", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)
    ax1.grid(True, linestyle=":", alpha=0.45)

    # Panel B: All-even-N feasibility envelope b^2 <= 1/N and scaled determinant curves
    Ns = [4, 6, 8, 10, 12, 14, 16, 18, 20]
    b2_max = [1.0 / n for n in Ns]
    ax2.fill_between(Ns, [0.0] * len(Ns), b2_max, color="#d8f0df", alpha=0.75, label=r"Explicit $V_1 \oplus V_3$ anti-state ($0 < b^2 \leq 1/N$)")
    ax2.plot(Ns, b2_max, "o-", color="#1d3557", linewidth=2.0, markersize=5.5, label=r"Critical boundary $b_*^2(N) = 1/N$")
    # Plot symmetric |W_N> locus b^2 = (N-1)/N
    w_locus = [(n - 1.0) / n for n in Ns]
    ax2.plot(Ns, w_locus, "s--", color="#c1121f", linewidth=1.6, markersize=4.8, label=r"Symmetric $|W_N\rangle$ locus $b^2 = (N-1)/N$")
    ax2.set_xticks(Ns)
    ax2.set_xlim(3.5, 20.5)
    ax2.set_ylim(0.0, 1.02)
    ax2.set_xlabel(r"Even qubit count $N$", fontsize=10)
    ax2.set_ylabel(r"Parameter $b^2$", fontsize=10)
    ax2.set_title(r"(b) All-Even-$N$ Disproof Envelope ($N \geq 4$)", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="center right", fontsize=8.0, frameon=True, framealpha=0.92)
    ax2.grid(True, linestyle=":", alpha=0.45)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_phase_diagram.pdf"))
    fig.savefig(os.path.join(out_dir, "fig1_phase_diagram.png"), dpi=200)
    plt.close(fig)


def make_fig2(out_dir: str) -> None:
    mp.mp.dps = 50
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel A: All-even-N 2x2 NPT principal minor eigenvalue vs exact full PPT (N=4, 6)
    Ns = [4, 6, 8, 10, 12, 14, 16]
    minor_eigs = []
    for N in Ns:
        m = mp.mpf(N - 1)
        ah = mp.mpf(N - 2) / (2 * N * m)
        off = mp.mpf(1) / (2 * N)
        lam = (ah - mp.sqrt(ah**2 + 4 * off**2)) / 2
        minor_eigs.append(float(-lam))  # plot magnitude |lambda_-| > 0

    ax1.plot(Ns, minor_eigs, "o-", color="#1d3557", linewidth=2.0, markersize=6, label=r"Analytical $2\times 2$ minor $|\lambda_-(N)|$ (all $2^{N-1}-1$ cuts)")
    # Exact full-matrix PPT negativity magnitudes at N=4 (rank-3) and N=6 (rank-10):
    ax1.scatter([4, 4, 4], [0.0959489849, 0.1407753767, 0.1628469547],
                color="#e76f51", marker="D", s=45, zorder=5, label=r"Exact full PPT $|\lambda_{\min}|$ ($N=4$ rank-3: $1{:}3$, $2{:}2$, $4{:}123$)")
    ax1.scatter([6, 6], [0.056676, 0.149274],
                color="#2a9d8f", marker="^", s=50, zorder=5, label=r"Exact full PPT $|\lambda_{\min}|$ ($N=6$: min/max over 31 cuts)")
    ax1.set_xticks(Ns)
    ax1.set_xlim(3.4, 16.6)
    ax1.set_ylim(0.0, 0.185)
    ax1.set_xlabel(r"Even qubit count $N$", fontsize=10)
    ax1.set_ylabel(r"Negative PT eigenvalue magnitude $|\lambda_{\min}|$", fontsize=10)
    ax1.set_title(r"(a) Universal Bipartite NPT Across All $2^{N-1}-1$ Cuts", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.3, frameon=True, framealpha=0.92)
    ax1.grid(True, linestyle=":", alpha=0.45)

    # Panel B: Rank-3 GME projector witness W_GME = (11/12)I - P_3 under white noise p
    ps = [mp.mpf(k) / mp.mpf(500) for k in range(0, 126)]  # p in [0, 0.25]
    ws = [(1 - p) * (-mp.mpf(1) / 12) + p * (mp.mpf(35) / 48) for p in ps]
    pf = [float(p) for p in ps]
    wf = [float(w) for w in ws]
    p_star = float(mp.mpf(4) / mp.mpf(39))

    ax2.axvspan(0.0, p_star, color="#d8f0df", alpha=0.75, label=r"Certified GME with $T \equiv 0$ ($0 \leq p < 4/39$)")
    ax2.plot(pf, wf, color="#1d3557", linewidth=2.2, label=r"$\mathrm{Tr}(W_{\mathrm{GME}}\,\rho_p) = \frac{39p - 4}{48}$")
    ax2.axhline(0.0, color="#c1121f", linestyle="--", linewidth=1.5, label=r"Biseparable boundary $\mathrm{Tr}(W_{\mathrm{GME}}\,\sigma) \geq 0$")
    ax2.scatter([0.0, p_star], [-1.0 / 12.0, 0.0], color=["#2a9d8f", "#c1121f"], zorder=5, s=46)
    ax2.annotate(
        r"$p = 0$: $-\frac{1}{12}$",
        xy=(0.0, -1.0 / 12.0), xytext=(0.03, -0.072),
        fontsize=8.5, arrowprops=dict(arrowstyle="->", color="#2a9d8f", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#2a9d8f", alpha=0.9),
    )
    ax2.annotate(
        r"$p_* = \frac{4}{39} \approx 0.1026$",
        xy=(p_star, 0.0), xytext=(0.13, -0.045),
        fontsize=8.5, arrowprops=dict(arrowstyle="->", color="#c1121f", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#c1121f", alpha=0.9),
    )
    ax2.set_xlim(-0.005, 0.25)
    ax2.set_ylim(-0.105, 0.135)
    ax2.set_xlabel(r"White-noise mixing fraction $p$", fontsize=10)
    ax2.set_ylabel(r"Witness value $\mathrm{Tr}(W_{\mathrm{GME}}\,\rho_p)$", fontsize=10)
    ax2.set_title(r"(b) Analytical Rank-3 GME Witness $W_{\mathrm{GME}} = \frac{11}{12}I_{16} - P_3$", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)
    ax2.grid(True, linestyle=":", alpha=0.45)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_rank3_gme_profile.pdf"))
    fig.savefig(os.path.join(out_dir, "fig2_rank3_gme_profile.png"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    out = os.path.dirname(os.path.abspath(__file__))
    make_fig1(out)
    make_fig2(out)
    print("FIGURES_GENERATED_OK")
