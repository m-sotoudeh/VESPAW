[Home](./index.md) | [Tutorial](./tutorial.md) | [How-To](./howto.md) | [Fundamentals](./fundamentals.md) | [GPU & Scaling](./gpu.md) | [Reference](./reference.md) | **Contributing**

---

# Contributing to VESPAW

Contributions covering bug fixes, physics validation, performance improvements, PAW setups, and documentation are welcome. Please observe the coding standards, `f90pp` preprocessor constraints, and regression checks below before opening a pull request.

---

## Codebase Structure Overview

| Path | Role |
|---|---|
| `src/vespaw.f90`, `vespaw_driver.f90` | Program entry point, MPI/CUDA initialization, outer SCF / MD / L-BFGS driver |
| `src/vespaw_cg.f90` | Block Davidson (`DAV`), `RMM-DIIS`, `CG`, subspace rotations, and GPU Davidson dispatch |
| `src/vespaw_mixer.f90` | Variational Hamiltonian optimizer, Anderson mixing, line search, and PAW gauge projection |
| `src/vespaw_dft.f90`, `vespaw_scantau.f90`, `vespaw_scannsph.f90` | LDA/GGA/SCAN/$\mathrm{r}^2\mathrm{SCAN}$/SCAN-L functionals and Euler–Lagrange sphere potentials |
| `src/vespaw_fock.f90` | Plane-wave exact exchange (`PBE0`/`HSE06`/`SCAN0`), BvK singularity, ACE, GPU Fock batching |
| `src/vespaw_lmto.f90`, `vespaw_ldaplusu.f90` | NTBO local orbitals, on-site hybrids (`PBE0r`/`PBE-SL0r`/`SCAN0r`), Dudarev DFT+$U$ |
| `src/vespaw_gpu.f90`, `vespaw_gpu_backend.cu` | Fortran ISO_C_BINDING interface, CUDA kernels, 5-buffer Davidson, LRU caches, auto-tuner |
| `src/vespaw_fft.f90`, `vespaw_waves1.f90`, `vespaw_augmentation.f90` | Distributed 3D FFTs, projectors/forces, one-center augmentation grids |
| `python/vespaw/` | Python API (`Calculation`, `results.h5` reader) and YAML schema frontend |
| `testsuite/` | 23 automated physics & cross-optimizer regression cases (`run.py`) |
| `doc/` | `theory.pdf`, `tutorial.pdf`, `manual.pdf`, `GPU_OPTIMIZATION.md`, `PHYSICS_AUDIT.md`, `FOCK_DESIGN.md` |

---

## Build & Preprocessor Rules (`f90pp`)

1. **Always write OpenMP directives in lowercase (`!$omp ...`):** The CP-PAW template preprocessor `f90pp` rewrites uppercase `!$OMP` into dead `!__OMP` comments, silently disabling OpenMP regions. Keep all directives lowercase (`!$omp parallel do`, `!$omp critical`, etc.).
2. **Thread safety inside OpenMP:** Use explicit thread-local buffers (never shared module globals such as scratch radial arrays) and remember that `TRACE$PUSH`/`POP`/`PASS` guards against parallel regions via `OMP_IN_PARALLEL()`.
3. **Editing `build/Makefile_bare.in`:** Running `config.status` does not update nested copies under `bin/<arch>/Objects/<mode>/`. Re-run the full `./configure --with-parmfile=...` whenever build rules change. Also ensure any template-free source files are listed with `-notemplates` in `build/Makefile_bare.in`.

---

## Verification Checklist Before Submitting a PR

Every physics or performance change should pass serial, MPI, and CUDA regression verification:

```sh
# 1. Rebuild both serial and MPI targets cleanly
make -j8 fast_new && make -j8 fast_parallel_new

# 2. Smoke + targeted physics tests (adjust cases to match edited subsystems)
python3 testsuite/run.py pbe_atom si8_gamma si_forces si_hybrid si_tscan

# 3. Verify 4-rank MPI parity
VESPAW_REGRESSION_NP=4 python3 testsuite/run.py pbe_atom si8_gamma

# 4. If CUDA code changed, verify forced GPU paths and run compute-sanitizer
VESPAW_GPU_FORCE=1 python3 testsuite/run.py si8_gamma si_hybrid si_tscan
compute-sanitizer --tool memcheck bin/linux_gfortran_cuda/vespaw_fast.x <case.cntl>
```

---

## License & Contact

*   **License:** GNU General Public License, version 3 ([GPL-3.0](https://github.com/u-gajera/VESPAW/blob/main/LICENSE)), derived from CP-PAW.
*   **Upstream Maintainer:** Mohsen Sotoudeh, Helmholtz Institute Ulm (HIU) / Karlsruhe Institute of Technology (KIT) (`mohsen.sotoudeh@kit.edu`).
*   **Repositories:** [m-sotoudeh/VESPAW](https://github.com/m-sotoudeh/VESPAW) · [u-gajera/VESPAW](https://github.com/u-gajera/VESPAW).
