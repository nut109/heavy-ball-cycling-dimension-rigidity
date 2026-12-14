# Revision History and Verification Audit Trail

## v1.0.0 (2026-12-14)
- **Initial public artifact release** accompanying *Dimension Rigidity of Polyak Heavy-Ball Cycling: Sharp 3D/4D and 5D/6D Separations* (`heavy-ball-cycling-dimension-rigidity`).
- **Main results certified:**
  - **Proposition 1.3**: Exact rational Sturm certification of the 11th-degree bilateral OZF no-cycle polynomial $P_{\mathrm{cv}}(u) > 5.34 \times 10^{-7}$ on $[-1, 1]$ at $P_{\mathrm{cv}} = (\frac{1}{20}, \frac{97}{200}, \frac{261723}{100000})$.
  - **Theorem 1.1 (3D vs. 4D)**: Sharp ambient-dimension separation $\Omega_{\mathrm{Cycle}}^{(3)} \subsetneq \Omega_{\mathrm{Cycle}}^{(4)}$ at $P_{\mathrm{alg}} = (\frac{1}{20}, \frac{97}{200}, g_{10})$, proved uniformly across all periods $K \ge 3$ via 11th-degree Chebyshev collapse, $L_A = [+1,+1,+1,-3]$, single $2$-step loop $L = [+1,-1]$, and Schur-complement rigidity ($\|S\|_{\mathrm{op}} \le 0.861850 < 1$).
  - **Theorem 1.2 (5D vs. 6D)**: Sharp ambient-dimension separation $\Omega_{\mathrm{Cycle}}^{(5)} \subsetneq \Omega_{\mathrm{Cycle}}^{(6)}$ at $P_{21} = (\kappa_{21}, \frac{769}{1250}, \frac{89631}{40000})$, proved uniformly across all periods $K \ge 3$ via 26th-degree 6-lag Chebyshev collapse and pure equality rigidity ($H = I_3, S = 0$) from two active loops $L_1 = [+1,+1,+1,+1,-4]$ and $L_2 = [+9,-4,-4,-4,+1,+1,+1]$.
- **Cross-verification audit:**
  - Primary verifier `code/certify_minimal_dimension.py` (exact `fractions.Fraction` outward intervals + square-free rational Sturm, zero floats): passed in 3.58 s.
  - Independent second verifier `code/verify_cross_check.py` (80-digit directed `decimal.Decimal` with non-rounding `copy_negate()`, division-free Chebyshev recurrences, explicit $\mathbb{R}^4$ ($100$ inequalities) and $\mathbb{R}^6$ ($441$ inequalities) THG coordinate checks): passed in 2.70 s.
  - Manuscript `paper/main.tex` compiled cleanly to 13-page `paper/main.pdf` with 0 warnings, 0 overfulls, and 0 errors.
