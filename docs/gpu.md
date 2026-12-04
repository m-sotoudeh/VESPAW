[Home](./index.md) | [Tutorial](./tutorial.md) | [How-To](./howto.md) | [Fundamentals](./fundamentals.md) | **GPU & Scaling** | [Reference](./reference.md) | [Contributing](./contribution.md)

---

# CUDA GPU Acceleration & Scaling

VESPAW includes a device-resident NVIDIA CUDA backend (`src/vespaw_gpu_backend.cu` and `src/vespaw_gpu.f90`) supporting standard semilocal GGAs, non-collinear spinors/SOC, orbital-$\tau$ meta-GGAs (`TSCANDELOC=T`), and plane-wave hybrid functionals (`PBE0`/`HSE06` + `ACE=T`), while matching CPU OpenBLAS/OpenMP energies within $< 10^{-7}\text{ Ha}$.

---

## GPU Architecture Highlights

*   **5-Buffer Device-Resident Block Davidson (`TDAV_GPU`):** Retains only five wave-function column arrays (`PB`, `HB`, `D`, `HD`, `W`) in device memory with folded subspace matrices. On 64-atom Si, this reduces host–device memory copies by **8.36×** (`430.7 GB` → `51.5 GB` → `6.4 GB`) and device-to-device copies by **99.1%**.
*   **256-Slot LRU Device Caches:** Reuses `cuFFT` plans (`FFT_PLAN_CACHE_SIZE = 256`), static reciprocal-space grid maps (`d_idx3d`, `d_g2`, `d_bucket`), and multi-k PAW projector matrices (`PRO_CACHE_MAX_SLOTS = 256`) across 216+ k-points with zero per-step host rebuilds.
*   **$\Gamma$-Point Real-Wavefunction Fast Paths:** `VESPAW$GPU_SET_REAL_WF` detects real $\Gamma$-point symmetries and dispatches to `cublasDgemm`, `cublasDsyrk`, and `cusolverDnDsyevd` for **2× FLOP throughput**, paired with a half-sphere Hermitian `TSUPER` GPU `VPSI` kernel.
*   **Nonlocal Projector Forces on GPU:** Evaluates `vespaw_gpu_force_nonlocal` directly on device for both `TSUPER` and `TINV` runs (`si64 W:FORCE 3.46 s → 0.74 s`).
*   **GPU Orbital-$\tau$ Meta-GGA (`TSCANDELOC=T`):** Streams $v_\tau$ into `TDAV_GPU` via `vespaw_gpu_dav_set_tau` and accumulates $-\tfrac{1}{2}\nabla \cdot v_\tau \nabla\psi$ on device (`kernel_gather_div3_htaupsi_add`), paired with thread-local sphere `VTAU` arrays for OpenMP CPU parity.
*   **GPU-Batched Plane-Wave Fock (`PBE0`/`HSE06`):** Precomputes compensation-charge matrices `QS(IQ)%CG` using BLAS3 `ZGEMM`, batches exact exchange over occupied orbitals in `FOCK_APPLYEXACT` (`vespaw_gpu_fock_begin`/`qbatch`/`end`), and executes ACE projections inside `TDAV_GPU` via pinned staging (`0 errors` verified under `compute-sanitizer --tool memcheck`).

---

## Smart Device-Class & Startup Auto-Tuner

At initialization (`vespaw_gpu_init`), VESPAW classifies the CUDA GPU via `cudaDevAttrIntegrated` and `cudaDevAttrSingleToDoublePrecisionPerfRatio` and runs a ~50 ms startup calibration comparing CPU `DSYEVD`/`ZGEMM` against cuSOLVER/cuBLAS, caching the tuned crossover in `$HOME/.vespaw/gpu_autotune_v1.cache`:

| Device Profile | Example Hardware | Default `min_eig` | Behavior |
|---|---|---|---|
| `datacenter_fp64` | NVIDIA A100, H100, B200 | `192` | High FP64 throughput & large HBM caches; offloads matrices early. |
| `integrated` | NVIDIA DGX Spark GB10 | `384` | Unified LPDDR5X memory; auto-tuner finds the exact CPU vs. GB10 `DSYEVD` crossover (~640). |
| `discrete_lowfp64` | GeForce RTX / L40S | `512` | High FP32/bandwidth but lower FP64 ratio; keeps small eigenproblems on CPU. |

Under MPI, each rank detects its local GPU via `OMPI_COMM_WORLD_LOCAL_RANK`, `SLURM_LOCALID`, `PMI_LOCAL_RANK`, or `MV2_COMM_WORLD_LOCAL_RANK`, and rank 0 broadcasts `(min_eig, min_gemm)` across the communicator so all ranks share identical thresholds.

---

## Verified Benchmarks (DGX Spark GB10 vs. 20-Core CPU)

Head-to-head full-capacity measurements on Si diamond $\Gamma$-point supercells (`EPWPSI=25 Ry`, `CDUAL=2.0`, `PBE`, `DAV+VARIATIONAL`) comparing tuned 20-core ARM CPU (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`) against **NVIDIA DGX Spark GB10** (48 SMs, ~460 GFLOP/s FP64, `pro_budget=4096 MB`):

| Supercell (`NB`) | Mode (`steps`) | Total Wall Time | `DAV` Time | Peak RSS RAM | GPU SM (avg / peak) | `procache` VRAM | Total Energy Diff vs. CPU |
|---|---|---|---|---|---|---|---|
| `si8` (`NB=24`) | CPU Max (15 it) | `1.70 s` | `1.23 s` | 339 MB | 0% (4.0 W) | — | ref (`-857.70858803 eV`) |
| `si8` (`NB=24`) | GPU Auto (15 it) | **`1.07 s` (1.59×)** | `0.53 s` | 1063 MB | 6% / 21% | 3.7 MB | `0.00e+00 eV` |
| `si64` (`NB=144`) | CPU Max (19 it) | `142.74 s` | `123.33 s` | 1153 MB | 0.2% (5.0 W) | — | ref (`-6936.63019397 eV`) |
| `si64` (`NB=144`) | GPU Auto (19 it) | **`34.30 s` (4.16×)** | `27.21 s` | 1128 MB | 71.1% / 95% | 232.0 MB | `0.00e+00 eV` |
| `si128` (`NB=280`) | CPU Max (5 st) | `206.27 s` | `151.99 s` | 3159 MB | 0.4% (5.4 W) | — | ref |
| `si128` (`NB=280`) | GPU Auto (5 st) | **`53.88 s` (3.83×)** | `37.46 s` | 1479 MB | 80.9% / 96% | 927.4 MB | `1.7e-6 eV` (`6.3e-8 Ha`) |
| `si216` (`NB=472`) | CPU Max (3 st) | `420.14 s` | `257.94 s` | 7946 MB | 0.4% (5.6 W) | — | ref (`-21296.76614310 eV`) |
| `si216` (`NB=472`) | GPU Auto (3 st) | **`138.49 s` (3.03×)** | `78.80 s` | 2393 MB | **86.5% / 96%** | 2637.9 MB | `0.00e+00 eV` |

### Nsight Systems (`si64`) & Plane-Wave Hybrid `PBE0` Highlights

*   **Nsight Systems Progression (Cycle 2 → Cycle 6, `si64`):** Total H2D + D2H copies dropped from `430,700 MB` → **`6,411 MB`** (`0.257 s`), D2D copies dropped `25,765 MB` → **`229 MB`**, and GPU kernel utilization rose to **`78.4%`** (87.8% in FP64 cuBLAS GEMM near GB10 peak ~400–430 GFLOP/s).
*   **Plane-Wave Hybrid `si_hybrid/pbe0_sym`:** GPU batching cut `FOCK_APPLYEXACT` from `6.26 s` → **`1.65 s`**, `FOCK__WBUILD` from `6.73 s` → **`2.46 s`**, and total wall time from `18.99 s` → **`13 s`** while reproducing `-214.35270965 eV`.

---

## Multi-GPU (`4×H100`) Scaling & Atom-Count Capacity

VESPAW uses two-level static MPI parallelism: k-point groups (`'KX'`, forced uniform for Fock) and plane waves inside each k-point group (`'K'`).

| System / Node | Multi-k Workloads (`NKPT >= 4`) | Single-$\Gamma$ Supercells (`NKPT = 1`) | Estimated Memory & Throughput Capacity (~4 e/atom) |
|---|---|---|---|
| **DGX Spark GB10** (119 GiB unified) | Shares k-groups cleanly | Fast up to `si128`–`si216` (3.0×–4.2× vs. CPU); saturates ~460 GFLOP/s FP64 and hits default `4096 MB` `procache` near ~270–280 Si atoms. | Raise `VESPAW_GPU_PROCACHE_MB` for 300–600 light atoms in memory; ~64–200 atoms practical throughput. |
| **Single 80 GB H100** (~34–67 TFLOP/s FP64) | Full 5-buffer GPU Davidson + Fock | Eliminates GB10's FP64 ceiling across dense BLAS3 and Davidson sweeps. | ~400–600 light atoms (~150–250 transition-metal oxide atoms); ~200–400 atoms comfortably fast. |
| **4× H100 Node** (320 GB HBM) | **Near-linear ~3.5–4× scaling** (`mpirun -np 4` gives `NTASKS_K = 1` per GPU). | Single-GPU Davidson/FFT kernels currently guard on `NTASKS == 1`; run 1 H100 per job for `NKPT = 1`. | ~200–400 atoms per k-group at 4× k-mesh throughput; distributed single-$\Gamma$ (500–800+ atoms) planned in Roadmap Step 4.1. |

*(Full benchmarking logs and hardware bottleneck analysis are documented in `doc/GPU_OPTIMIZATION.md`.)*

---

## GPU Environment Variables

| Variable | Default | Description |
|---|---|---|
| `VESPAW_USE_GPU` | `1` (CUDA build) | Set `0` (or `false`) to disable CUDA and run CPU-only OpenBLAS/FFTW3. |
| `VESPAW_GPU_ID` | auto (`local_rank % ndev`) | Pin a specific CUDA device ordinal. |
| `VESPAW_GPU_AUTOTUNE` | `1` | `0`: static device profile only; `1`: load/save `~/.vespaw/gpu_autotune_v1.cache`; `2`: re-benchmark and print tuned cutoffs. |
| `VESPAW_GPU_FORCE` | `0` | Set `1` to force GPU execution regardless of problem size (testing/validation). |
| `VESPAW_GPU_STATS` | `0` | Set `1` to print GPU kernel, cache hit, real-GEMM, and Fock dispatch statistics at exit. |
| `VESPAW_GPU_PROCACHE_MB` | auto (`4096` GB10) | VRAM/unified memory budget (MB) for the 256-slot multi-k GPU projector cache. |
| `VESPAW_GPU_FFT_MEM_MB` | auto (profile-based) | Workspace budget (MB) for batched `cuFFT` transforms. |
| `VESPAW_GPU_MIN_EIG` | tuned (`192` / `384` / `512`) | Minimum matrix dimension $N$ to dispatch `DSYEVD`/`ZHEEVD` to `cuSOLVER`. |
| `VESPAW_GPU_MIN_GEMM` | tuned | Minimum $M \cdot N \cdot K$ threshold to offload dense matrix multiplies to `cuBLAS`. |
| `VESPAW_GPU_MIN_FFT` / `_VPSI` / `_VEC` / `_PROCACHE` | profile-based | Element-count thresholds for `cuFFT`, fused `VPSI`, vector kernels, and projector caching. |
