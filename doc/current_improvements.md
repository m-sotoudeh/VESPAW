# VESPAW GPU, CPU & Physics Improvements Summary (Before vs. After)

Summary of verified efficiency, throughput, and correctness improvements implemented across PRs #1–#9 on `gpu-cuda-optimization` (targeting `m-sotoudeh/VESPAW#2`), benchmarked on a 20-core ARM + NVIDIA DGX Spark GB10 node (`48` SMs, ~460 GFLOP/s FP64, 119 GiB unified RAM).

**Verification & Numerical Parity:**
- **Energy parity (GPU vs. optimized CPU):** `0.00e+00 eV` on `si8`, `si64`, `si216`; `1.7e-6 eV` (`6.3e-8 Ha`) on `si128`; exact printed force parity on `si64` (`0.00211331 eV/Å`).
- **Regression & memory safety:** `16/16` unique regression cases pass (`si_hybrid`, `si_tscan`, `si8_gamma`, `si_forces`, `si_relax`, `symmetry_si`, `si_pbe`, `si_r2scan`, `si_soc`, `nio_afm`, `nio_dftu`, `nio_pbe0r`, `al_hot`, `symmetry_al`, `h2o_dipole`, `mgo_pbesl0r`), 2-rank MPI parity verified (`-214.35270965 eV` on `si_hybrid/pbe0_sym`), and `compute-sanitizer --tool memcheck` under `VESPAW_GPU_FORCE=1` reports **`0` errors**.

---

## 1. System & Hardware Efficiency (Before vs. After)

| Efficiency Metric | Before (Original CPU / 1st-Gen GPU) | After (PRs #1–#9) | Improvement |
|---|---|---|---|
| **Host↔GPU Data Traffic (`si64`)** | `430,700 MB` (`430.7 GB` H2D+D2H) | **`6,411 MB`** (`6.4 GB`, `0.26 s` total) | **67× less traffic** |
| **GPU-to-GPU Copies (`si64`, D2D)** | `25,765 MB` (7-buffer Davidson) | **`229 MB`** (5-buffer Davidson) | **-99.1% (112× less)** |
| **Davidson GPU VRAM Footprint** | 7 wave-function buffers | **5 wave-function buffers** | **-29% VRAM** |
| **GPU Kernel Utilization** | ~16% active on small cells (`84%` sync wait); `54.3%` in Cycle 4 | **`78.4%`** (`si64` span) / **`86.5%` avg, `96%` peak SM** (`si216`) | **Near-saturated FP64** |
| **cuFFT & Projector Caching** | 32-slot FFT cache, 1-slot projector cache (rebuilt every k-point) | **256-slot cuFFT + 256-slot multi-k LRU projector cache** | **Zero host rebuilds** |
| **Peak Host RSS (`si216`)** | `7,946 MB` (CPU) | **`2,393 MB`** (GPU Auto + `2.64 GB` procache) | **3.3× lower host RSS** |
| **Small-Cell Dispatch (`si_pbe` / `si8`)** | Unconditional offload (**3.8×–3.9× slower** than CPU on tiny grids) | **Cached startup auto-tuner (`VESPAW_GPU_AUTOTUNE`)** | **1.59× faster on `si8`**, zero small-cell regression |
| **Multi-GPU / Multi-Node Init** | Manual device selection, per-rank thresholds | **Auto local-rank binding + MPI rank-0 threshold broadcast** | **Clean multi-GPU scaling** |

---

## 2. End-to-End & Kernel Runtime Speedups (DGX Spark GB10 vs. 20-Core CPU)

| Benchmark / Kernel | Before | After | Speedup |
|---|---|---|---|
| **`si32`** (32 atoms, 300 it — total wall) | `506.02 s` (orig CPU) | `331.10 s` (opt CPU) / **`99.97 s`** (GPU) | **1.53×** (CPU) / **5.06×** (GPU) |
| **`si64`** (64 atoms, 19 it — total wall) | `180.66 s` (orig CPU) | `142.74 s` (opt CPU) / **`34.30 s`** (GPU) | **1.27×** (CPU) / **5.27×** (GPU) |
| **`si128`** (128 atoms, 5 steps — total wall) | `206.27 s` (opt CPU) | **`53.88 s`** (GPU) | **3.83×** vs. opt CPU |
| **`si216`** (216 atoms, 3 steps — total wall) | `420.14 s` (opt CPU) | **`138.49 s`** (GPU) | **3.03×** vs. opt CPU |
| **`VOFRHO: PAIRP`** (`si32` / `si64`) | `21.29 s` / `2.06 s` | **`< 1 s`** / **`< 0.3 s`** | **>20×** / **>7×** |
| **`W:SPHERE`** (`si32` / `si64`) | `41.36 s` / `5.03 s` (broken `!$OMP`) | **`6.92 s`** / **`0.74 s`** (fixed `!$omp`) | **6.0×** / **6.8×** |
| **`W:FORCE`** (`si32` / `si64`) | `12.65 s` / `3.46 s` | **`2.39 s`** / **`0.74 s`** (GPU forces) | **5.3×** / **4.7×** |
| **`PBE0` Fock (`si_hybrid/pbe0_sym`)** | `FOCK_APPLYEXACT 6.26 s`, `WBUILD 6.73 s` (`18.99 s` total) | **`1.65 s`**, **`2.46 s`** (**`13 s`** total) | **3.8×** (`APPLYEXACT`) / **2.7×** (`WBUILD`) |
| **Bare-Shell CPU `FOCK__FORCE`** (`pbe0_sym`) | `48.55 s` (OpenMP/OpenBLAS thrashing) | **`4.85 s`** (work-size OpenMP guards) | **10.0×** |
| **Orbital-$\tau$ Meta-GGA (`nio_tscan`)** | `2.35 s/step` (outer OpenMP contention) | **`1.24 s/step`** (+ GPU `TSCANDELOC`) | **1.9×** |

---

## 3. Beyond Speed: Physics, Portability & Correctness

1. **CPU-Only Optimizations (`~1.3×–1.5×` without GPU):** Activated real OpenMP via lowercase `!$omp` (`f90pp` fix) and resolved latent thread-safety races (`src/vespaw_fft.f90`, `src/vespaw_radial.f90`, `src/vespaw_trace.f90`), added `DSYEVD`/`DSYGVD`/`ZHEEVD` and BLAS3 `DGEMM`/`ZGEMM` fast paths, precomputed sparse Gaunt tables in `POTENTIAL_PAIRP`, and guarded Fock OpenMP loops against OpenBLAS contention.
2. **20 Physics & Numerical Bug Fixes (`P1`–`P20`):** Resolved issues across `PAIRP` multipoles, non-collinear SOC mixing, space-group symmetry/BZ weighting, meta-GGA `TAU_V`/orbital-$\tau$ stress, `GAMMASUPER` inner products, occupations/DFT-D3/DFT/electrostatics/hybrids, per-`IQ` Fock stripe bounds, and async GPU ACE host memory safety (see [`doc/PHYSICS_AUDIT.md`](PHYSICS_AUDIT.md)).
3. **Zero-Config Hardware Auto-Tuner:** `VESPAW_GPU_AUTOTUNE` classifies `datacenter_fp64` (A100/H100/B200), `integrated` (GB10), and `discrete_lowfp64` (RTX/L40S) GPUs and caches a ~50 ms startup calibration in `$HOME/.vespaw/gpu_autotune_v1.cache`.

For full profiling progressions (`nsys`), architectural details, and multi-GPU (`4×H100`) scaling analysis, see [`doc/GPU_OPTIMIZATION.md`](GPU_OPTIMIZATION.md).
