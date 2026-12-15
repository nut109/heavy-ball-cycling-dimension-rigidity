# Revision History and Verification Audit Trail

## v1.0.2 (2026-12-15)
- **Author metadata updated:**
  - Added second author Shibo Zheng (`2023151610075@stu.scu.edu.cn`, ORCID `0009-0006-4347-0098`) across `paper/main.tex`, `paper/main.pdf`, `README.md`, `CITATION.cff`, `.zenodo.json`, and `LICENSE`.
  - All five SHA-256 verification scripts and logs in `SHA256SUMS` remain byte-for-byte identical to `v1.0.0`.

## v1.0.1 (2026-12-15)
- **Permanent Zenodo archival DOIs embedded:**
  - Embedded the Zenodo Software Archive Concept DOI (`10.5281/zenodo.25222408`) and standalone Preprint DOI (`10.5281/zenodo.25223188`) into `paper/main.tex` (Appendix B), `paper/main.pdf`, `README.md`, `CITATION.cff`, and `.zenodo.json`.
  - All five SHA-256 verification scripts and logs in `SHA256SUMS` remain byte-for-byte identical to `v1.0.0`.

## v1.0.0 (2026-12-15)
- **Initial public GitHub/Zenodo release (`doi:10.5281/zenodo.25222409`, Concept DOI `10.5281/zenodo.25222408`):**
  - Merged PR #1 hardening exact verification & CI audit:
    - Added exact symbolic $\mathbb{Q}(\sqrt{5})[g]$ identity check in `code/certify_minimal_dimension.py` proving $((1-\kappa)g)^4 \det_{10}(g) \equiv (A_4(g) + \sqrt{5}B_4(g)) / 4\times 10^8$ identically across all powers $g^0,\dots,g^4$, closing $g_* = g_{10}$ symbolically.
    - Added independent 80-digit directed-rounding `decimal.Decimal` centered mean-value branch-and-bound positivity covers for $R_7(u) > 0.031$ ($17$ sub-boxes) and $R_{20}(u) > 0.09$ ($433$ sub-boxes) on $[-1, 1]$ in `code/verify_cross_check.py` (removing unused helper code so every docstring claim is directly executed and verified independently of Sturm sequences).
    - Added GitHub Actions CI workflow (`.github/workflows/verify.yml`) running `make sha256 && make verify-all` across Python 3.11, 3.12, and 3.13, and refreshed provenance logs and `SHA256SUMS`.
  - **Main results certified:**
    - **Proposition 1.3**: Exact rational Sturm certification of the 11th-degree bilateral OZF no-cycle polynomial $P_{\mathrm{cv}}(u) > 5.34 \times 10^{-7}$ on $[-1, 1]$ at $P_{\mathrm{cv}} = (\frac{1}{20}, \frac{97}{200}, \frac{261723}{100000})$.
    - **Theorem 1.1 (3D vs. 4D)**: Sharp ambient-dimension separation $\Omega_{\mathrm{Cycle}}^{(3)} \subsetneq \Omega_{\mathrm{Cycle}}^{(4)}$ at $P_{\mathrm{alg}} = (\frac{1}{20}, \frac{97}{200}, g_{10})$, proved uniformly across all periods $K \ge 3$ via 11th-degree Chebyshev collapse, $L_A = [+1,+1,+1,-3]$, single $2$-step loop $L = [+1,-1]$, and Schur-complement rigidity ($\|S\|_{\mathrm{op}} \le 0.861850 < 1$).
    - **Theorem 1.2 (5D vs. 6D)**: Sharp ambient-dimension separation $\Omega_{\mathrm{Cycle}}^{(5)} \subsetneq \Omega_{\mathrm{Cycle}}^{(6)}$ at $P_{21} = (\kappa_{21}, \frac{769}{1250}, \frac{89631}{40000})$, proved uniformly across all periods $K \ge 3$ via 26th-degree 6-lag Chebyshev collapse and pure equality rigidity ($H = I_3, S = 0$) from two active loops $L_1 = [+1,+1,+1,+1,-4]$ and $L_2 = [+9,-4,-4,-4,+1,+1,+1]$.
  - **Cross-verification audit:**
    - Primary verifier `code/certify_minimal_dimension.py` (exact `fractions.Fraction` outward intervals + square-free rational Sturm, zero floats): passed in 3.59 s.
    - Independent second verifier `code/verify_cross_check.py` (80-digit directed `decimal.Decimal` with non-rounding `copy_negate()`, division-free Chebyshev recurrences, explicit $\mathbb{R}^4$ ($100$ inequalities) and $\mathbb{R}^6$ ($441$ inequalities) THG coordinate checks): passed in 3.45 s.
    - Manuscript `paper/main.tex` compiled cleanly to 14-page `paper/main.pdf` with 0 warnings, 0 overfulls, and 0 errors.
