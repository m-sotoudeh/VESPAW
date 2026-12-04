[Home](./index.md) | [Tutorial](./tutorial.md) | [How-To](./howto.md) | [Fundamentals](./fundamentals.md) | [GPU & Scaling](./gpu.md) | **Reference** | [Contributing](./contribution.md)

---

# Reference: Functionals, Keywords, Status & Citations

Quick-reference tables for all exchange–correlation functionals, input blocks, feature maturity, official PDF manuals, and scientific citations.

---

## Exchange–Correlation Functional Matrix

Select functionals via `!CONTROL!DFT TYPE=`. Entries marked **libxc** match `libxc 7.1.2` and VASP pointwise to $\sim 10^{-15}$.

| Rung | `TYPE` / Options | Name / VASP Tag | Description & Validation |
|---|---|---|---|
| LDA | `1` / `'PZ'` | PZ | Perdew–Zunger (1981) parameterization of Ceperley–Alder QMC (**libxc**) |
| LDA | `2` / `'PW92'` | PW92 | Perdew–Wang 1992 correlation (**libxc**) |
| LDA | `3` | Slater X | Slater exchange only (**libxc**) |
| GGA | `10` / `'PBE'` | PBE / `'PE'` | Perdew–Burke–Ernzerhof (default; **libxc**, VASP) |
| GGA | `11` / `'RPBE'` | RPBE / `'RP'` | Hammer–Nørskov revised PBE (**libxc**, VASP) |
| GGA | `12` / `'PW91'` | PW91 / `'91'` | Perdew–Wang 1991 (**libxc**, VASP) |
| GGA | `13` / `'REVPBE'` | revPBE / `'RE'` | Zhang–Yang revPBE, $\kappa=1.245$ (**libxc**, VASP) |
| GGA | `14` / `'PBESOL'` | PBEsol / `'PS'` | PBE revised for solids (**libxc**, VASP) |
| GGA | `5001` / `'BLYP'` | BLYP | Becke 88 exchange + LYP correlation (**libxc**) |
| GGA | `81` | BP86 | PZ + Becke 88 + Perdew 86 (**libxc**) |
| meta-GGA | `20` / `'SCANL'` | SCAN-L / `SCANL` | Deorbitalized SCAN using density Laplacian $\nabla^2 n$ (**libxc**, VASP) |
| meta-GGA | `21` / `'SCAN'` + `TSCANDELOC=T` | TSCAN / `SCAN` | Orbital-$\tau$ SCAN (**libxc**, VASP, GPU) |
| meta-GGA | `22` / `'R2SCAN'` + `TSCANDELOC=T` | $\mathrm{r}^2\mathrm{SCAN}$ / `R2SCAN` | Regularized & restored SCAN, orbital $\tau$ (**libxc** $10^{-14}$, VASP, GPU) |
| Local Hybrid | `TYPE='PBE'` + `!NTBO MODUS='HYBRID'` | PBE0r | PBE + on-site NTBO exact exchange (`HFWEIGHT`) |
| Local Hybrid | `TYPE='PBE'` + `!NTBO ... DCTYPE='SCANL'` | PBE-SL0r | PBE everywhere; on-site SCAN-L + exact exchange swap term |
| Local Hybrid | `TYPE='SCAN'`/`'R2SCAN'` + `TSCANDELOC=T` + `!NTBO` | SCAN0r / $\mathrm{r}^2\mathrm{SCAN0r}$ | Orbital-$\tau$ meta-GGA + on-site NTBO exact exchange |
| PW Hybrid | `TYPE='PBE'` + `!FOCK AEXX=0.25` | PBE0 | Full plane-wave + PAW exact exchange (`ACE=T`, GPU-batched) |
| PW Hybrid | `TYPE='PBE'` + `!FOCK AEXX=0.25 HFSCREEN=0.2` | HSE06 | Range-separated short-range $\mathrm{erfc}(\mu r)/r$ exchange ($\mu=0.2\text{ \AA}^{-1}$) |
| PW Hybrid | `TYPE='SCAN'`/`'R2SCAN'` + `TSCANDELOC=T` + `!FOCK` | SCAN0 / $\mathrm{r}^2\mathrm{SCAN0}$ | Orbital-$\tau$ meta-GGA + full plane-wave PAW exact exchange |

*(Legacy types `-10`, `-12`, `5002`, and single-component types `10001`–`10007` are retained only for reproducing historical results.)*

---

## Core Input Blocks Cheat Sheet

| Block (File) | Common Keywords | Purpose |
|---|---|---|
| `!GENERIC` (`.cntl`) | `NSTEP`, `DT`, `START=T\|F`, `FORCES=T`, `STRESS=T` | Step limit, CP time step, restart switch, analytic force/stress |
| `!FOURIER` (`.cntl`) | `EPWPSI` (Ry), `CDUAL` (`2.0` semilocal, `4.0` Fock) | Wave-function cutoff and density-grid factor |
| `!DFT` (`.cntl`) | `TYPE`, `TSCANDELOC`, `SPINORBIT`, `DIPOLECORR`, `ANGULARXC='EXACT'` | Functional, orbital-$\tau$, SOC, slab dipole, exact sphere XC |
| `!FOCK` (in `!DFT`) | `AEXX`, `HFSCREEN`, `ACE=T\|F` | Plane-wave exact exchange fraction, screening ($\text{\AA}^{-1}$), ACE |
| `!NTBO` (in `!DFT`) | `MODUS='HYBRID'`, `HFWEIGHT`, `DCTYPE='SCANL'`, `K2` | Natural tight-binding orbital on-site local hybrids |
| `!PSIDYN` (`.cntl`) | `OPTIMIZER='DAV\|RMM\|CG\|EDFT\|MD'`, `MIXER='VARIATIONAL\|PULAY\|ANDERSON'`, `EDIFF`, `MIXTOL`, `MIXG0SQ`, `RMMDELAY`, `SAFEORTHO`, `STOP=T` | Eigensolver, SCF optimizer, tolerances, Kerker $q_0^2$ |
| `!RDYN` (`.cntl`) | `OPTIMIZER='LBFGS'`, `FMAX[EV/AA]`, `MAXSTEP[AA]`, `NMEM` | Structural relaxation & MD thermostats |
| `!CELL` (`.cntl`) | `MOVE=T`, `CONSTRAINTTYPE='FREE\|NOSHEAR\|ISOTROPIC'`, `P[GPA]`, `STRESS[GPA]`, `SMAX[GPA]` | Joint/fixed-fractional cell optimization & external Cauchy loads |
| `!KPOINTS` (`.strc`) | `SYMMETRY=T`, mesh divisions | k-point sampling and space-group symmetry |
| `!OCCUPATIONS` (`.strc`) | `NSPIN=1\|2\|3`, `CHARGE[E]`, `!DFTU` | Spin channels / non-collinear spinors, net charge, Hubbard $U$ |
| `!HDF5OUT` (`.cntl`) | `READ=T FILE='results.h5'` | Structured HDF5 output for Python |

---

## Feature Maturity Status & Known Limitations

*   **Stable:** Variational HM (`DAV`, `RMM`, `CG`), Pulay/Anderson mixing, LDA/GGA functionals, `PBE0r` & `PBE-SL0r`, Dudarev DFT+$U$, space-group symmetry, serial & MPI parity, `vespaw` CLI, regression suite (`doc/FEATURES.md`).
*   **Experimental:** Plane-wave hybrids (`PBE0`, `HSE06`, `SCAN0`, $\mathrm{r}^2\mathrm{SCAN0}$), orbital-$\tau$ meta-GGAs (`SCAN`, $\mathrm{r}^2\mathrm{SCAN}$) & `SCAN0r`, joint atom+cell L-BFGS, `EDFT` direct minimization, spin–orbit coupling, Bengtsson dipole correction, CUDA GPU backend, YAML frontend, Python API, and 105-element `potentials/` library.
*   **Critical Warnings (`doc/KNOWN_ISSUES.md`):**
    *   Do **not** enable `GAMMASUPER=T` (known energy discrepancy).
    *   Check PAW setup validation status before production use (setups in `testsuite/` are validated; Pd, Sn, Au, Ta, W, and Ba in `potentials/` have known caveats listed in `doc/KNOWN_ISSUES.md`).
    *   Relax molecules/slabs in large vacuum with `MIXER='PULAY'` under L-BFGS, and warm-start 200+ atom bulk cells from random orbitals using ~30 `OPTIMIZER='MD'` steps before HM.

---

## Full Repository PDF Books

*   [Input Reference Manual (`doc/manual.pdf`)](https://github.com/u-gajera/VESPAW/blob/main/doc/manual.pdf) — complete documentation of every `.cntl` and `.strc` keyword.
*   [Theory and Methods (`doc/theory.pdf`)](https://github.com/u-gajera/VESPAW/blob/main/doc/theory.pdf) — mathematical derivations and code structure.
*   [Hands-On Tutorial (`doc/tutorial.pdf`)](https://github.com/u-gajera/VESPAW/blob/main/doc/tutorial.pdf) — step-by-step worked examples (`examples/tutorial/`).

---

## Citing VESPAW

If you publish work using VESPAW, please cite:

```bibtex
@article{sotoudeh2026certificates,
  author  = {Sotoudeh, Mohsen},
  title   = {Detecting False Self-Consistency in Density-Functional Calculations},
  journal = {arXiv:2611.20789 [cond-mat.mtrl-sci]},
  year    = {2026},
  doi     = {10.48550/arXiv.2611.20789}
}

@software{sotoudeh2026vespaw,
  author  = {Sotoudeh, Mohsen},
  title   = {{VESPAW}: variational electronic structure with projector augmented waves},
  year    = {2026},
  version = {1.0.4},
  doi     = {10.5281/zenodo.23295633},
  url     = {https://github.com/m-sotoudeh/VESPAW}
}

@article{blochl1994paw,
  author  = {Bl{\"o}chl, Peter E.},
  title   = {Projector augmented-wave method},
  journal = {Physical Review B},
  volume  = {50},
  pages   = {17953},
  year    = {1994}
}

@article{sotoudeh2017localhybrid,
  author  = {Sotoudeh, M. and Rajpurohit, S. and Bl{\"o}chl, P. and Mierwaldt, D. and Norpoth, J. and Roddatis, V. and Mildner, S. and Kressdorf, B. and Ifland, B. and Jooss, C.},
  title   = {Electronic structure of {Pr$_{1-x}$Ca$_x$MnO$_3$}},
  journal = {Physical Review B},
  volume  = {95},
  pages   = {235150},
  year    = {2017}
}
```
