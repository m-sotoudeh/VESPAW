# VESPAW: Variational Electronic Structure with Projector Augmented Waves

<img src="assets/vespaw-logo.png" alt="VESPAW Logo" width="240" align="left" style="margin-right: 20px; margin-bottom: 10px;"/>

**VESPAW** is a plane-wave electronic-structure code based on the projector augmented-wave (PAW) method, developed from [CP-PAW](https://github.com/cp-paw/cp-paw) (Peter E. Blöchl) while retaining its input format, PAW setup construction, and Car–Parrinello molecular dynamics.

Its core innovation is **variational self-consistency**: rather than mixing electron densities heuristically, VESPAW treats the Kohn–Sham Hamiltonian itself as the optimization variable, evaluates the Mermin free energy for the true eigenstates of every trial Hamiltonian, and accepts a step only when this energy does not increase. Every printed energy is therefore a strict upper bound of the ground state, complemented by **C1/C2 convergence certificates** (`arXiv:2611.20789`), `libxc`-audited functionals, plane-wave & on-site hybrids, L-BFGS structural optimization, MPI/OpenMP parallelism, and a device-resident NVIDIA CUDA backend.

<br clear="left"/>

---

## Key Features

*   **Variational Self-Consistency (`MIXER='VARIATIONAL'`):**
    *   **Hamiltonian Minimization (HM, default):** Optimizes the effective Hamiltonian parameters $\boldsymbol{\theta}$ via Kerker-preconditioned Anderson steps with monotone energy backtracking and explicit PAW gauge projection. Compatible with Block Davidson (`DAV`), RMM-DIIS (`RMM`), and Conjugate Gradients (`CG`).
    *   **Direct Minimization (DM, `OPTIMIZER='EDFT'`):** Minimizes the Mermin free energy jointly over orbitals and an auxiliary occupation Hamiltonian.
    *   **Convergence Certificates:** Built-in **C1** (variational descent probe) and **C2** (frozen-orbital Janak derivative test) certify both stationarity and Hamiltonian consistency.
*   **Audited Exchange–Correlation Functionals:**
    *   **LDA & GGAs:** PZ, PW92, PBE (default), RPBE, PW91, revPBE, PBEsol, BLYP, BP86 — checked pointwise against `libxc 7.1.2` (~$10^{-15}$) and VASP.
    *   **Meta-GGAs:** Orbital-$\tau$ SCAN (`TSCANDELOC=T`), regularized $\mathrm{r}^2\mathrm{SCAN}$, and deorbitalized SCAN-L with full Euler–Lagrange one-center potentials.
*   **Plane-Wave & On-Site Hybrids + DFT+$U$:**
    *   **Plane-Wave Hybrids (`!DFT!FOCK`):** PBE0, HSE06, SCAN0, and $\mathrm{r}^2\mathrm{SCAN0}$ with PAW pair densities, Born–von-Kármán $\mathbf{G}=0$ singularity treatment, k-points, forces, stress, and Adaptively Compressed Exchange (`ACE=T`, ~19× faster).
    *   **On-Site Local Hybrids (`!NTBO`):** PBE0r, PBE-SL0r, SCAN0r, and $\mathrm{r}^2\mathrm{SCAN0r}$ in natural tight-binding orbitals at nearly semilocal cost for large correlated oxides.
    *   **Dudarev DFT+$U$:** Spinor-general on-site penalty acting inside $\Delta H$ with full variational consistency.
*   **Relativity, Magnetism & Geometry Optimization:**
    *   Scalar-relativistic PAW setups, collinear and non-collinear spin (`NSPIN=3`), spin–orbit coupling (`SPINORBIT=T`), space-group symmetry (`SYMMETRY=T`), finite-temperature Mermin smearing, and Bengtsson dipole correction (`DIPOLECORR=T`).
    *   Exact analytic PAW forces & Nielsen–Martin Cauchy stress driving safeguarded joint atom+cell **L-BFGS** (`!RDYN OPTIMIZER='LBFGS'`, `!CELL MOVE=T`) under target pressure or external stress tensors.
*   **NVIDIA CUDA GPU, MPI & OpenMP Parallelism:**
    *   **CUDA Backend (`src/vespaw_gpu_backend.cu`):** 5-buffer device-resident Block Davidson (`-99.1%` D2D copies, `8.36×` less host–device traffic), 256-slot cuFFT & multi-k projector LRU caches, real-wavefunction $\Gamma$-point fast paths, GPU orbital-$\tau$ (`TSCANDELOC=T`), GPU-batched Fock exact exchange, and a cached startup hardware auto-tuner (`VESPAW_GPU_AUTOTUNE`).
    *   **Hybrid Parallelism:** Two-level MPI (k-point groups + plane waves) and OpenMP CPU multithreading with verified serial/MPI regression parity.
*   **Modern Tooling & Verification:**
    *   Unified `vespaw` CLI launcher, ASE importer (`vespaw convert`), validated YAML input frontend (`vespaw run`), HDF5 (`results.h5`) Python API, and a 23-case regression suite (`testsuite/run.py`).

---

## Navigation

*   **New to VESPAW?**
    *   Start with the **[Step-by-Step Tutorial](./tutorial.md)** to install VESPAW, build CPU/MPI or CUDA binaries, and run your first calculation.
*   **Want to accomplish a specific DFT task?**
    *   Check out the **[How-To Guides](./howto.md)** for CLI, YAML, and Python workflows plus worked input recipes (PBE, metals, AFM NiO+$U$, local & plane-wave hybrids, SCAN, SOC, L-BFGS, and C1/C2 checks).
*   **Would you like to learn the physics and algorithms behind VESPAW?**
    *   Read the **[Physics & Mathematical Fundamentals](./fundamentals.md)** covering PAW, Hamiltonian-space variational SCF, the PAW gauge mode, C1/C2 certificates, ACE, forces, and stress.
*   **Running on NVIDIA GPUs or multi-GPU nodes?**
    *   Explore **[CUDA GPU Acceleration & Scaling](./gpu.md)** for solver architecture, startup auto-tuning profiles, DGX Spark GB10 vs. CPU benchmarks (`si8`–`si216`), `4×H100` scaling, and GPU environment variables.
*   **Looking up functional names, keywords, or status?**
    *   See the **[Reference & Functionals Guide](./reference.md)** for the complete XC table, `.cntl`/`.strc` block cheat sheet, and official PDF manuals.
*   **Want to contribute to the project?**
    *   Read the **[Contribution Guidelines](./contribution.md)** for the source code layout, `f90pp` build rules, and regression test checklist.
*   **If you find VESPAW useful, please consider citing:**
    *   Method paper: [arXiv:2611.20789](https://arxiv.org/abs/2611.20789) (*Detecting False Self-Consistency in Density-Functional Calculations*)
    *   Software DOI: [10.5281/zenodo.23295633](https://doi.org/10.5281/zenodo.23295633)
    *   Upstream & GPU repositories: [m-sotoudeh/VESPAW](https://github.com/m-sotoudeh/VESPAW) · [u-gajera/VESPAW](https://github.com/u-gajera/VESPAW)
