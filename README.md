# Disproof of the Even-$N$ Pure-State Anti-State Conjecture

Companion artifact repository for **Lluis Eriksson**, *Disproof of the Even-$N$ Pure-State Anti-State Conjecture and Analytical Genuine Multipartite Entanglement Without Full-Body Correlations* (December 2026).

This work unconditionally disproves Conjecture 1 of Tran, Zuppardo, de Rosier, Knips, Laskowski, Paterek, and Weinfurter (*Phys. Rev. A* **95**, 062331, 2017) for every even $N \ge 4$, establishes the exact sharp existence phase boundary $b^2 \le 1/4$ at $N = 4$ (including an analytic proof that $|W_4\rangle$ admits no anti-state), proves an exact minimal-rank dichotomy at $N = 4$ (no pure anti-state for any $b \in (0,1)$ vs. an explicit rank-2 anti-state at $b = 1/2$), and constructs the first analytical rank-3 four-qubit GME state without four-partite correlations certified by the exact projector witness $W_{\mathrm{GME}} = \frac{11}{12}I_{16} - P_3$ ($p_* = 4/39$).

## Repository Structure

- `paper/main.tex` and `paper/main.pdf`: Full self-contained manuscript with complete analytical proofs.
- `verify/verify_zero_float.py`: Layer 1 zero-float exact rational and $\mathbb{Q}(\zeta_{12})$ verification certificates (AST `(0, 0, 0)`).
- `verify/hp_check.py`: Layer 2 $55$-digit `mpmath` numerical verification (`HP_ALL_PASS`).
- `verify/check_tex_parity.py`: Direct LaTeX table-cell parser verifying digit-for-digit agreement with Layers 1 and 2.
- `tests/test_certificates.py`: Layer 3 `pytest -v -W error` test suite with adversarial negative controls.
- `lean/`: Layer 4 `Init`-only Lean 4.36.0 formalization of $18$ universal algebraic and sum-of-squares theorems (`-DwarningAsError=true`, axioms strictly $\subseteq \{\texttt{propext}, \texttt{Quot.sound}\}$).
- `figures/make_figures.py`: Reproducible $50$-digit `mpmath` vector figure generator.

## Quick Verification

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
python verify/check_tex_parity.py
pytest -v -W error tests/test_certificates.py
cd lean && lake clean && lake build && lake env lean EvenNAntistate/AuditAxioms.lean
```

## License

MIT License (see `LICENSE`).
