# Rotation-induced isospectrality breaking of charged black holes in dynamical Chern–Simons gravity — code and data

Reproducibility package for

> A. Rout, *Rotation-induced isospectrality breaking of charged black holes in dynamical
> Chern–Simons gravity* (2026).

It contains the solvers, symbolic-verification scripts, unrounded numerical data and figure
scripts behind every number and figure in the paper, as listed in its Data Availability
statement. The companion axial Reissner–Nordström paper is arXiv:2610.38742.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166181.svg)](https://doi.org/10.5281/zenodo.25166181)

**Author:** Abhishek Rout, University of South Carolina
([ORCID 0009-0009-1118-1007](https://orcid.org/0009-0009-1118-1007))

## Headline results reproduced here

| Quantity | Value | Script |
|---|---|---|
| Overlap cores (Q = 0) | 𝒞₃ = −0.829514 − 0.433941i, 𝒞₁ = 0.476159 + 0.194920i | `numerics/headline_shift.py` |
| Mixing coefficient | 𝒮 = −0.10452 − 0.05856i | 〃 |
| Physical coefficient | 𝒜 = 4π³𝒮 = −12.96 − 7.26i, M δω⁺_mix = 𝒜 χ² ζ | 〃 |
| Polar/axial ratio | \|δω⁺_mix / δω⁻\| = 0.68 χ² | 〃 |
| Weak-charge slope | γ₂ᵇᵇ = 1.46 + 0.07i, c₂,mag = 1.458; ratio 1.691 at q = 0.6 | `numerics/fit_weak.py` |
| Source weights (App. C) | off-shell identity holds for all ℓ (exact) | `symbolic/source_weights/` |
| Field-variable dependence (App. B7) | h^{μν} variables: 𝒮 × (2.14 + 0.18i); row operation 1.56 + 0.06i | `symbolic/source_weights/alt*.py`, `row.py` |
| Change of variables (App. B7) | k_{μν} map, all components verified | `symbolic/source_weights/appB7_kmap_check.py` |
| Complex-scaling cross-check (App. F, Tables VII–XII) | agrees with continued fraction to ≲ 10⁻⁴ | `validation/` |

## Conventions

* **Solver units:** 2M = 1, so M ω = ω/2. On the Reissner–Nordström backbone r₊ + r₋ = 1,
  Q_num = √(r₊ r₋) and q = Q/M = 2 Q_num. Data files state which unit they use in their column names.
* **Modes:** axisymmetric (m = 0), fundamental (n = 0) polar ℓ′ = 2 gravitational mode, coupled to
  the pseudoscalar ℓ = 1, 3 through rotation.
* **Normalisation ratios:** N₃ = 168/(320π), N₁ = 72/(320π); 𝒮 = N₃𝒞₃ + N₁𝒞₁.
* **Coupling:** ζ = α²/(β κ M⁴), κ = 8π (paper convention). ζ_YY = 16πα²/(βM⁴) = 128π² ζ.
* **Field variables:** the mixing coefficient is defined for the contravariant partition
  (τ^{μν} = −2αC^{μν} lowered with the static metric), App. B.

## Repository layout

```
solvers/                 core libraries (imported by the scripts)
  cf_gen.py              Leaver continued fraction (RN, axial bands), intertwined Zerilli eigenfunction,
                         driven pseudoscalar solve and overlap core 𝒞_ℓ  (App. D)
  cs.py                  complex-scaling (exterior) discretisation, Q = 0  (App. F)
  cs_rn.py               complex-scaling discretisation on the RN backbone  (App. F)
numerics/
  headline_shift.py      𝒞₃, 𝒞₁, 𝒮, 𝒜 and the polar/axial ratio  (Sec. VII B, Eq. 34)
  charge_sweep.py        regenerates data/charge/charge_sweep_q.csv  (Sec. VII C, App. E4)
  fit_weak.py            weak-charge fit γ₂ᵇᵇ, c₂,mag and finite-q ratios  (Sec. VII C)
  angle_scan_leaver.py   rotation-angle independence of the continued-fraction overlap  (App. F)
  convergence_scan.py    angle scans at two integration lengths (Fig. D data)
  convergence_resolution.py  resolution study (Fig. D, panel a data)
  axial_check.py         axial overlap c⁻₀₂ in the same framework  (Sec. VII D, App. E5)
  superpotential_check.py  test of the analytic superpotential reconstruction  (App. D)
validation/              complex-scaling cross-checks  (App. F, Tables in App. F)
  direct_eigenvalues.py  two- and three-field eigenvalue solves vs bookkeeping coupling g
  adjoint_diagnostics.py discrete bilinear adjoint identity, trial functions of the adjoint table
  threefield_tracking.py polar fraction, eigenvalue gap, g⁶ fit stability
  frozen_vs_selfconsistent.py  ω-dependent vs frozen-ω coupling
  theta_scan.py          scaling-angle scan (Fig. angle data)
  grid_convergence.py, small_angle_scan.py, charged_complex_scaling.py
recurrence/
  rn_bands.py            six-term recurrence bands on the RN backbone; `python rn_bands.py s|a`
                         (pseudoscalar | gravitational-led axial, ~4 s each) reproduces
                         data/recurrence/rn_recurrence.txt character for character
  schw_bands.py          Schwarzschild three-term recurrence (Q = 0 limit, Leaver 1985)
symbolic/
  source_weights/        App. B source and App. C weights (sympy); see "Symbolic checks" below
  normalisation/         κ normalisation of 𝒟, C-tensor and axial anchor (Sec. IV, App. B)
figures/                 one script per paper figure + the PDFs used in the paper
data/                    archived unrounded data (see "Data files")
```

## Installation

Python ≥ 3.10. Tested with Python 3.13, NumPy 2.5, SciPy 1.18, SymPy 1.14, mpmath 1.3,
Matplotlib 3.11, qnm 0.4.4.

```bash
pip install -r requirements.txt
```

`qnm` is needed only for Fig. 6 (Kerr baseline). LaTeX is not required (Matplotlib mathtext).

## Reproduction

Run each script **from its own folder**; scripts locate `solvers/` and `data/` relative to
themselves and write their outputs to the current folder.

```bash
# Headline numbers (≈3 s)
cd numerics && python headline_shift.py              # Eq. (34)
python fit_weak.py                       # reads data/charge/charge_sweep_q.csv
python charge_sweep.py                   # ≈20 s; writes ./charge_sweep_q.csv (matches archive to 2e-7)
python angle_scan_leaver.py              # ≈40 s; θ-independence for θ ∈ [0.44, 0.54]
python axial_check.py                    # axial overlap −24.745 − 12.627i (solver units) = 32 c⁻₀₂

# All figures (≈30 s); outputs fig*.pdf / fig*.png in figures/
cd ../figures && bash make_all.sh

# Complex-scaling validation (seconds each; frozen_vs_selfconsistent ≈2 min)
cd ../validation && python direct_eigenvalues.py 0.5 36 3040   # args: θ, S, N
python adjoint_diagnostics.py; python threefield_tracking.py; python theta_scan.py
python charged_complex_scaling.py; python grid_convergence.py; python frozen_vs_selfconsistent.py
```

| Figure in paper | Script | Input |
|---|---|---|
| Fig. 1 (RN baseline spectrum) | `figures/fig1_spectrum.py` | `data/baseline/rn_spectrum_q.csv` |
| Fig. 2 (coupling 𝒟⁽⁰⁾₃→₂, Eq. 17) | `figures/fig2_coupling.py` | closed form |
| Fig. 3 (spin scaling; charge ratio) | `figures/fig34_scaling.py` | `data/charge/charge_sweep_q.csv` |
| Fig. 4 (fractional size) | `figures/fig6_relsize.py` | 𝒜 and `qnm` Kerr ℓ = 2, m = 0 |
| Fig. 5 (convergence, App. D3) | `figures/figD_convergence.py` | `data/convergence/fig7*.json` |
| Fig. 6 (scaling-angle stability, App. F3) | `figures/fig_angle_stability.py` | `data/validation/theta_scan_*.json` |

| Table in paper | Script | Data |
|---|---|---|
| III, IV (baseline QNMs) | `solvers/cf_gen.py`, `recurrence/rn_bands.py` | `data/baseline/rn_spectrum_q.csv`, `data/recurrence/` |
| V (weak-charge ratios) | `numerics/fit_weak.py` | `data/charge/charge_sweep_q.csv` |
| VII (ω-dependence of coupling) | `validation/frozen_vs_selfconsistent.py` | `data/validation/a5_N1520.csv` |
| VIII (direct eigenvalues) | `validation/direct_eigenvalues.py` | `data/validation/direct_eigenvalues_N3040.csv` |
| IX (channel reconciliation) | `numerics/headline_shift.py`, `validation/direct_eigenvalues.py` | `data/validation/` |
| X (adjoint identity, trial functions) | `validation/adjoint_diagnostics.py` | `data/validation/adjoint_diagnostics.json` |
| XI (complex-scaling convergence) | `validation/grid_convergence.py`, `theta_scan.py` | `data/validation/complex_scaling_theta_scan.csv` |
| XII (charged backbone, complex scaling) | `validation/charged_complex_scaling.py` | `data/validation/b5.json` |

### Symbolic checks (`symbolic/source_weights/`)

Scripts exchange intermediate results as pickles in the working folder. Order and approximate
run times on one core:

```bash
python appB7_kmap_check.py               # App. B7 k_{μν} map (seconds)
python appB7_gauge_check.py              # App. B7 gauge step: G-only non-RW amplitude, δG[£ξg]=0,
                                         # App. C identity with gauge-invariant Ψ_even (~10 min; output in .out)
python linY.py                           # builds GY.pkl: RW-gauge δG_ab with generic Y(θ) (~1 min)
python exact.py                          # all eight weights, exact in L at rational test points
python ident2.py                         # 30-digit diagnostics of the TF projection, L = 6…132 and non-integer L
python jet2.py                           # builds the off-shell residual → res_jet.pkl (minutes)
python jet4.py H0_1 H0_2 H0_3            # jet coefficients cancel identically (up to ~20 min per group)
python jet5.py                           # H0 coefficient with M symbolic
python dfull.py 3 ; python dfull.py 1    # C-tensor on slow Kerr → Clow_{3,1}.pkl (~15 s each)
python ndn.py                            # parses 𝒩↓, 𝒩↑ of App. C (data/appC_N_polynomials.tex)
python assemble3.py 3 2 ; python assemble3.py 1 2   # 𝒟 rebuilt end to end: prints S+ref = 0 (~2–3 min)
                                         # (S = −𝒟_printed; the overall sign is an orientation convention and cancels in 𝒟𝒟†)
python alt.py ; python alt_run.py        # h^{μν} field variables: 𝒮_cov/𝒮 = 2.14 + 0.18i (alt.py ~5 min)
python row.py                            # X₁ = −0.0551 − 0.0387i, X₂ = 0.0019 − 0.0083i; row operation 1.56 + 0.06i
```

`symbolic/normalisation/` (each ≲ 2 min): `ctens.py`, `c0.py` (C-tensor normalisation, τ = −2αC),
`lin.py` → `dG.pkl`, then `test2.py` (even weights act on lower-index δG_ab with no extra factor),
`odd2.py` (axial anchor: reproduces C_dCS Θ = 96πMf/r⁵ Θ, ratio 1 — fixes κ = 8π).

## Data files

| File | Content | Units / columns |
|---|---|---|
| `data/charge/charge_sweep_q.csv` | two-channel charge sweep, unrounded | all in solver units (2M = 1): ω₀ (column `ReMw0`, so Mω₀ = value/2), 𝒞₃, 𝒞₁, δω = 𝒮(q) |
| `data/baseline/rn_spectrum_q.csv` | RN baseline QNMs, grav ℓ=2, scalar ℓ=2,3 | Mω; convergence N=200 vs 300 |
| `data/baseline/kerr_l2m0.json` | Kerr s=−2, ℓ=2, m=0 baseline (qnm 0.4.4) | (χ, Re Mω, Im Mω) |
| `data/recurrence/rn_recurrence.txt` | six-term recurrence coefficients c_j(n, ω), App. D | 2M = 1; header explains |
| `data/recurrence/rn_{axial,scalar}_band.txt` | band polynomials by channel | 〃 |
| `data/validation/direct_eigenvalues_N3040.csv` | direct two/three-field solves vs g | solver units |
| `data/validation/complex_scaling_theta_scan.csv` | scaling-angle scan of cores | θ in rad |
| `data/validation/a5_N1520.csv` | frozen vs self-consistent ω coupling | solver units |
| `data/validation/theta_scan_{fixed,old}.json` | corrected and principal-branch (pre-correction) scans, Fig. angle | — |
| `data/validation/adjoint_diagnostics.json` | trial functions and adjoint residuals, App. F table | — |
| `data/validation/direct_*.json` | direct solves at other (θ, S, N) | — |
| `data/validation/b5.json` | charged complex-scaling check | — |
| `data/convergence/*.json` | continued-fraction angle and resolution scans, Fig. D | angles in degrees |
| `data/appC_N_polynomials.tex` | 𝒩↓_ℓ, 𝒩↑_ℓ exactly as printed in App. C | LaTeX |

## Verification of this package

Every script was re-run from a clean copy of this repository (Python 3.13, Linux, one core) and
its output compared with the archived data and the paper:

* `headline_shift.py`, `fit_weak.py`: values above, to all printed digits.
* `charge_sweep.py`: archived CSV reproduced to ≤ 1.6 × 10⁻⁷ (relative).
* `recurrence/rn_bands.py`: `rn_recurrence.txt` reproduced identically.
* `validation/*`: regenerated JSON identical to `data/validation/` to ≤ 2 × 10⁻¹¹.
* All six figure scripts: pixel-identical to the figures in the paper.
* `appB7_gauge_check.py`: generated polar components leave Regge–Wheeler gauge only through G; δG[£_ξ g] = 0;
  App. C identity holds with the gauge-invariant Ψ_even (ℓ = 1, 3 → ℓ′ = 2, off shell); fails with G dropped.
* Symbolic: App. B7 map (all components True), exact weights (residual 0, symbolic in L),
  𝒟 rebuilt end to end (S + ref = 0 for 3→2 and 1→2), field-variable ratios, κ normalisation.
  The full jet-coefficient cancellation (`jet2.py` + `jet4.py` over all 15 jets, ≈1 h) was run
  during the work on the paper (all 15 coefficients vanish identically) and not repeated here.

## Citation

Please cite the paper and this archive:

> A. Rout, *Code and data for: Rotation-induced isospectrality breaking of charged black holes in
> dynamical Chern–Simons gravity*, Zenodo (2026),
> [doi:10.5281/zenodo.25166181](https://doi.org/10.5281/zenodo.25166181).

```bibtex
@software{Rout2026_KNdCS_code,
  author    = {Rout, Abhishek},
  title     = {Code and data for: Rotation-induced isospectrality breaking of charged black holes in dynamical {Chern--Simons} gravity},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25166181},
  url       = {https://doi.org/10.5281/zenodo.25166181}
}
```

GitHub's "Cite this repository" button uses `CITATION.cff`.

## License

Code: MIT (`LICENSE`). Data, figures and text: CC BY 4.0 (`LICENSE-DATA`).
