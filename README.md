# Dimension Rigidity of Polyak Heavy-Ball Cycling: Sharp 3D/4D and 5D/6D Separations

[![Exact Algebraic Verification](https://github.com/nut109/heavy-ball-cycling-dimension-rigidity/actions/workflows/verify.yml/badge.svg)](https://github.com/nut109/heavy-ball-cycling-dimension-rigidity/actions/workflows/verify.yml)
[![Preprint DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25223188.svg)](https://doi.org/10.5281/zenodo.25223188)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25222408.svg)](https://doi.org/10.5281/zenodo.25222408)

**Authors:** Fashen Ren (`fren483@connect.hkust-gz.edu.cn`, ORCID: [0009-0006-4822-8620](https://orcid.org/0009-0006-4822-8620)), Shibo Zheng (`2023151610075@stu.scu.edu.cn`, ORCID: [0009-0006-4347-0098](https://orcid.org/0009-0006-4347-0098))  
**Repository:** [github.com/nut109/heavy-ball-cycling-dimension-rigidity](https://github.com/nut109/heavy-ball-cycling-dimension-rigidity)  
**Preprint (Zenodo DOI):** [10.5281/zenodo.25223188](https://doi.org/10.5281/zenodo.25223188)  
**Software Archive (Zenodo Concept DOI):** [10.5281/zenodo.25222408](https://doi.org/10.5281/zenodo.25222408)  
**Manuscript:** [paper/main.pdf](paper/main.pdf) (14 pages, LaTeX source in [paper/main.tex](paper/main.tex))  
**2020 Mathematics Subject Classification:** `90C25` (Primary); `65G20`, `90C22`, `37N40` (Secondary)  
**Keywords:** Polyak heavy-ball method, smooth strongly convex optimization, periodic cycling, mixed-harmonic cycles, minimal ambient dimension, dimension rigidity, Schur complement, Chebyshev polynomials, Sturm sequence, computer-assisted proof  
**License:** Code & logs under [MIT](LICENSE); manuscript under CC BY 4.0

---

## Theorem-to-Artifact Verification Map

Every result in [paper/main.pdf](paper/main.pdf) is either proved purely analytically or cross-verified by **two independent zero-dependency implementations** using entirely separate arithmetic stacks: (1) exact arbitrary-precision `fractions.Fraction` outward intervals + square-free rational Sturm sequences (`code/certify_minimal_dimension.py`, **zero IEEE-754 floating-point trust**), and (2) $80$-digit directed-rounding `decimal.Decimal` intervals + division-free Chebyshev recurrences + explicit coordinate-level verification of all $K^2$ Taylor–Hendrickx–Glineur interpolation inequalities (`code/verify_cross_check.py`):

| Result | Scope | Proof Type | Verification Code & Logs | Status |
|---|---|---|---|---|
| **Theorem 2.1** (Section 2) | Radical-free bilateral Chebyshev polynomial reduction $P_d(u)$ (degree $\lvert d\rvert + 1$) & all-period duality | Purely analytic | — | Proved |
| **Lemma 3.1 & Theorem 3.2** (Section 3) | $\mathbb{Z}$-zero-sum closed-loop potential cancellation, exact chirality duality $\mathcal{K}_{K-n,K-m} \equiv \mathcal{K}_{m,n}$, and Schur-complement rank rigidity ($H = I_r,\; \lVert S\rVert_{\mathrm{op}} < 1 \Rightarrow d \ge 2r$) | Purely analytic | Chirality cross-checked in `code/certify_minimal_dimension.py` | Proved |
| **Proposition 1.3** (Section 2) | $P_{\mathrm{cv}} = (\frac{1}{20}, \frac{97}{200}, \frac{261723}{100000})$: $11$th-degree rational $P_{\mathrm{cv}}(u) > 5.34 \times 10^{-7}$ on $[-1, 1]$ ($P_{\mathrm{cv}} \notin \Omega_{\mathrm{Cycle}}$) | Exact rational Sturm + Decimal-80 cover | `code/certify_minimal_dimension.py`, `code/verify_cross_check.py` → `logs/certify_exact_fraction.log`, `logs/verify_cross_check.log` | Certified (2/2, 0 floats) |
| **Theorem 1.1** (Section 4) | **Sharp 3D vs. 4D separation** at $P_{\mathrm{alg}} = (\frac{1}{20}, \frac{97}{200}, g_{10})$: $\Omega_{\mathrm{Cycle}}^{(3)} \subsetneq \Omega_{\mathrm{Cycle}}^{(4)}$ uniformly across all $K \ge 3$ ($\lVert S\rVert_{\mathrm{op}} \le 0.861850 < 1$) | Exact Sturm ($M_8, R_7$) + single-loop Schur CAP + explicit $\mathbb{R}^4$ THG check ($100$ ineqs.) | `code/certify_minimal_dimension.py`, `code/verify_cross_check.py` → `logs/certify_exact_fraction.log`, `logs/verify_cross_check.log` | Certified (2/2, 0 floats) |
| **Theorem 1.2** (Section 5) | **Sharp 5D vs. 6D separation** at $P_{21} = (\kappa_{21}, \frac{769}{1250}, \frac{89631}{40000})$: $\Omega_{\mathrm{Cycle}}^{(5)} \subsetneq \Omega_{\mathrm{Cycle}}^{(6)}$ uniformly across all $K \ge 3$ (pure equality rigidity $H = I_3,\; S = 0$) | Exact Sturm ($R_{20}$) + two-loop equality CAP + explicit $\mathbb{R}^6$ THG check ($441$ ineqs.) | `code/certify_minimal_dimension.py`, `code/verify_cross_check.py` → `logs/certify_exact_fraction.log`, `logs/verify_cross_check.log` | Certified (2/2, 0 floats) |
| **Section 6 Diagnostics** | Global $\mathbb{R}^3$ Karp sweep at $P_{\mathrm{alg}}$ ($\max\lVert S\rVert_{\mathrm{op}} \approx 0.81257$), $K=5$ 1D tightness ($1.000000$), $K=13$ harmonic decoupling, interior $P_{6\mathrm{D}}$ $32$-cycle | Numerical diagnostic | `scripts/explore_dimension_bounds.py` (`make explore`) | Reproduced |

---

## Directory Layout

```text
heavy-ball-cycling-dimension-rigidity/
├── README.md                              # Overview, theorem-to-artifact map, reproducibility & BibTeX
├── HISTORY.md                             # Revision history and verification audit trail
├── CITATION.cff                           # Machine-readable citation metadata (GitHub / Zenodo)
├── .zenodo.json                           # Archival metadata (author, MSC 2020, keywords)
├── LICENSE                                # MIT License (code & logs); manuscript under CC BY 4.0
├── Makefile                               # One-command verification, provenance logging, SHA-256 & PDF build
├── SHA256SUMS                             # Verbatim SHA-256 manifest for code, scripts & logs
├── .github/workflows/verify.yml           # GitHub Actions CI (Python 3.11/3.12/3.13: sha256 + verify-all)
├── .gitignore
├── code/
│   ├── certify_minimal_dimension.py       # Primary verifier: exact Fraction outward intervals + rational Sturm + Q(sqrt(5))[g] identity
│   └── verify_cross_check.py              # Second verifier: 80-digit directed Decimal + B&B covers (P_cv, R_7, R_20) + R^4/R^6 THG checks
├── logs/
│   ├── certify_exact_fraction.log         # Verbatim provenance-stamped log from primary exact verifier (~3.6 s)
│   └── verify_cross_check.log             # Verbatim provenance-stamped log from Decimal-80 cross-checker (~3.6 s)
├── paper/
│   ├── main.tex                           # Complete 14-page LaTeX manuscript (0 warnings, 0 overfulls)
│   └── main.pdf                           # Compiled PDF from paper/main.tex
└── scripts/
    └── explore_dimension_bounds.py        # Section 6 sharpness & diagnostic exploration script
```

---

## Quick Reproducibility

Requirements: Python 3.9+ (standard library only for `code/*`; `numpy` only for the optional diagnostic script `scripts/explore_dimension_bounds.py`) and `pdflatex` to rebuild `paper/main.pdf`.

```bash
# 1. Verify SHA-256 integrity of all archived scripts and logs
make sha256

# 2. Run both independent zero-dependency algebraic verifiers (~6 s total)
make verify-all

# 3. Re-run with full host/Python/SHA-256 provenance headers into logs_repro/
make verify-all-logged

# 4. Run Section 6 sharpness diagnostics (requires numpy)
make explore

# 5. Rebuild paper/main.pdf from source (3 passes)
make pdf
```

---

## Citation

```bibtex
@misc{RenZheng2026HeavyBallDimensionRigidity,
  author       = {Fashen Ren and Shibo Zheng},
  title        = {Dimension Rigidity of Polyak Heavy-Ball Cycling: Sharp 3D/4D and 5D/6D Separations},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25223188},
  url          = {https://doi.org/10.5281/zenodo.25223188},
  note         = {Preprint. Companion verification software and logs archived at https://doi.org/10.5281/zenodo.25222408 and https://github.com/nut109/heavy-ball-cycling-dimension-rigidity}
}
```
