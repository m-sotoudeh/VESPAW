# GPU port of VESPAW: design note

Started 2026-12-05. Goal: a GPU build of VESPAW compiled with nvfortran that runs the
SCF (Davidson and RMM-DIIS), forces, stress, the PAW one-center terms, the mixer,
plane-wave Fock exchange and the on-site hybrids on NVIDIA GPUs, 5-10x faster than a
full CPU node for systems of 100 atoms and more, with no change to the physics.

This note replaces stages 0-3 of the earlier GPU plan.

## 1. Ground rules

1. **No physics change.** The GPU build evaluates the same equations with the same
   algorithms, in the same order of operations wherever that order is visible in the
   result. No bug fixes, no new terms, no changed defaults ride along with GPU work.
   A physics bug found on the way is written down in Sec. 9 and fixed separately on dev,
   with its own commit and test.
2. **The CPU build is untouched.** Built without `CPPVAR_GPU`, every executable gives
   bit-identical output to dev HEAD on the full regression suite. All GPU code sits in
   OpenACC directives (comments for gfortran) or in `#IF DEFINED(CPPVAR_GPU)` blocks.
3. **GPU results agree with the CPU** to the regression tolerances (energy 1e-8 Ha,
   forces 1e-6 Ha/bohr, stress 1e-6 Ha) on every regression case, with GPU paths
   forced on (`VESPAW_GPU=FORCE`, Sec. 4.4) so that small cases exercise them.
4. **Same iteration counts.** For a converged run the number of SCF iterations, Davidson
   sweeps and RMM steps must match the CPU run (differences only from round-off at a
   stopping threshold). A changed count means a changed algorithm.
5. **Residency first.** Data lives on the device for the whole SCF step. Host-device
   copies happen only for quantities the host really needs (energies, small subspace
   matrices below the GPU eigensolver threshold, output).

## 2. Design lessons

| Observation (per-call offload, Si supercells) | Consequence here |
|---|---|
| Per-call offload with copy + `cudaStreamSynchronize` per call made small cells 3.8-3.9x slower than CPU, 84% of wall time in sync/copy | Residency from stage 1 on, size thresholds per kernel, never sync inside a band loop |
| Device-resident Davidson cut si64 host-device traffic from 431 GB to 6.4 GB | Stage 2 starts with the data layout, not with kernels |
| 88% of GPU kernel time is FP64 ZGEMM/DGEMM, 9% cuFFT | cuBLAS for every wave-function contraction, batched cuFFT |
| Projector functions rebuilt per k-point dominated ADDPRO/PROJECTIONS | Keep beta_lmn(G) on the device per k-point (memory-bounded cache) |
| With NTASKS>1 per k-group every GPU path fell back to CPU | Stage 3 GPU-aware MPI for the plane-wave distribution, not only k-points |
| RMM-DIIS never got a GPU path | RMM is a first-class stage-2 target (it is the preferred solver) |
| On-site hybrid (NTBO), one-center XC and mixer stayed on CPU | Stage 3 targets, profiled on the TM-oxide cases of Sec. 7 |
| f90pp turned `!$OMP` into `!__OMP` (CPU OpenMP silently off) | f90pp must pass `!$acc` through (stage 0) |
| Startup auto-tuning of thresholds, OpenMP/OpenBLAS oversubscription | Thresholds are fixed per device class, readable in the .prot, overridable by env |

## 3. Hardware and compiler

- **Compiler:** NVIDIA HPC SDK (nvfortran, >= 24.x) with OpenACC and the CUDA libraries
  that ship with it (cuFFT, cuBLAS, cuSOLVER, NCCL), and HPC-X Open MPI built CUDA-aware.
  Not available as a module on JUSTUS 2 (only PGI 18.10). Options: install the SDK in
  $HOME on JUSTUS 2, or use HoreKa (A100/H100, nvhpc module).
- **Development machine:** JUSTUS 2 `gpu` partition, 14 nodes with 2 GPUs each
  (type to be confirmed on the first job). Correctness work fits there. The final
  5-10x claim is measured on the best FP64 GPU we can get (A100/H100).
- **Mac / 24-core box:** CPU build only. Used to check rule 2 (bit-identical CPU output)
  and to keep the gfortran build compiling with all directives present.

## 4. Programming model

### 4.1 OpenACC for data and loops, NVIDIA libraries for the heavy math

- Arrays that live through an SCF step get `!$acc enter data create/copyin` when they are
  allocated and `!$acc exit data delete` when they are deallocated. Present-table lookups
  (`present(...)`) on every kernel make a missing transfer a runtime error, not a silent copy.
- Pointwise and gather/scatter loops (V*psi on the grid, G-sphere packing, preconditioner,
  density accumulation, one-center radial loops) become `!$acc parallel loop` with
  explicit `present` clauses.
- cuFFT, cuBLAS and cuSOLVER are called from Fortran through nvfortran's `cufft`, `cublas`
  and `cusolverdn` modules inside `!$acc host_data use_device(...)`. One wrapper module
  (`src/vespaw_gpu.f90`) owns handles, plans, streams and the CPU fallbacks, so callers
  never see CUDA types.
- CUDA Fortran or CUDA C kernels only where OpenACC cannot reach the needed performance,
  decided per kernel from a profile, never up front.

### 4.2 Build

- `f90pp.sed` gets `s/!__acc /!$acc /g` next to the existing `!__omp` rule. With gfortran
  the directives stay comments (no `-fopenacc`).
- The GPU build is its own ARCH, not a new make target: `installation/parms.nvhpc_gpu.txt`
  (ARCH `nvhpc_gpu`: nvfortran `-mp -acc=gpu -gpu=cc70,cuda12.9 -Minfo=accel`,
  `-cudalib=cufft,cublas,cusolver`, `-DCPPVAR_GPU`, NVHPC's BLAS/LAPACK, HPC-X MPI).
  `./configure --with-parmfile=installation/parms.nvhpc_gpu.txt` and the usual `make fast`,
  `make fast_parallel` put `vespaw_fast.x` and `vespaw_fast_mpi.x` in `bin/nvhpc_gpu/`.
  On JUSTUS 2 the V100S needs `cc70` and CUDA 12.9 (CUDA 13 dropped Volta).
- Stage 0 also needs a plain CPU nvfortran build (`parms.nvhpc_cpu.txt`, ARCH `nvhpc_cpu`,
  no `-acc`) to pass the full suite. Any difference there is a compiler or language issue
  to fix before GPU work.
- HPC-X (Open MPI 4.1) hangs in `MPI_Init` when an MPI binary is started without a launcher
  (singleton: `fork_hnp` never gets the orted URI). The `vespaw` dispatcher picks the MPI
  binary whenever `SLURM_NTASKS` is set, so inside an sbatch script a plain `vespaw x.cntl`
  hangs with the nvhpc builds. Start MPI runs with `mpirun`, serial runs outside the
  launcher variables (the regression job unsets them).

### 4.3 MPI and devices

- One MPI rank per GPU, bound by local rank. Within the existing 'K' (k-point group) and
  'MONOMER' communicators nothing changes on the CPU side.
- Stage 3: CUDA-aware MPI so `MPE$TRANSPOSE` (the all-to-all in the distributed 3D FFT)
  and `MPE$COMBINE` take device buffers. Fallback: stage through pinned host buffers.

### 4.4 Run-time control

`VESPAW_GPU=AUTO` (default in the GPU build: thresholds decide per kernel), `ON`, `OFF`
(CPU paths inside the GPU build), `FORCE` (all thresholds zero, for testing).
The .prot reports the device, the thresholds and per-kernel GPU/CPU counts.

## 5. Stages and acceptance

### Stage 0: nvfortran build (2 weeks)

- f90pp `!$acc` passthrough, `parms.nvhpc_cpu`, `parms.nvhpc_gpu`, make targets.
- nvfortran CPU build passes the full regression suite (`testsuite/`), serial and MPI.
- GPU build with an empty `vespaw_gpu` module (init, device query, report) runs the suite
  unchanged.
- **Accept:** suite green with nvfortran CPU and with the GPU build at `VESPAW_GPU=OFF`.
  gfortran build still bit-identical to dev HEAD.

**Status 2026-12-05 (JUSTUS 2, dev e0aa1e5, NVHPC 25.7, V100S).** nvfortran compiles the
code unchanged. Suites: gfortran 23/25, nvhpc_cpu 20/25, nvhpc_gpu (`VESPAW_GPU=ON`, V100S)
20/25. The GPU build reproduces the nvhpc_cpu build to 1e-8 eV in every case (no device
code yet). Failures: the two YAML cases (ASE missing in the job's Python, all builds), the
two atom cases (HPC-X singleton hang, see 4.2: they pass when run serially, diff 4e-10 and
1.5e-9 Ha), and NiO `dav_coldseed` (issue G1 in section 9: a different rounding path meets
the residual stop 0.32 meV high). Every other energy, gap and iteration count agrees with
gfortran within the suite tolerances.

### Stage 1: library offload with residency where it is cheap (4-6 weeks)

- 3D FFTs of wave functions and densities on cuFFT, batched over bands (the existing
  `PLANEWAVE_FFTGTOR_MU`/`RTOG_MU` batch layout), plans cached per grid and batch size.
- Dense algebra on cuBLAS/cuSOLVER: `LIB$MATMULC8`, `LIB$ADDPRODUCTC8`,
  `PLANEWAVE$SCALARPRODUCT`, `LIB$DIAGC8`, `LIB$GENERALEIGENVALUEC8` and their real
  variants, behind size thresholds.
- **Accept:** suite green at `VESPAW_GPU=FORCE`, iteration counts unchanged, profile of
  Si64 and NiO-PBE0r showing where time goes now. No speedup target yet.

**Implemented 2026-12-05 (all in `src/vespaw_gpu.f90`, hooks are one `IF(GPU$USE(...))`
branch each, the CPU code after them is untouched):**

| Hook | Device routine | Notes |
|---|---|---|
| `PLANEWAVE_FFTGTOR(_MU)`, `PLANEWAVE_FFTRTOG(_MU)` (`vespaw_fft.f90`) | `GPU$PWFFT` | only when one task holds the whole grid. The sphere is scattered into the full box and one batched 3D cuFFT replaces the three stripe passes. Batches are powers of two (at most 512 MiB of data), so plans stay few however NFFT varies. Covers `PLANEWAVE$FFT` and, pair by pair, `PLANEWAVE$SUPFFT` |
| `LIB$MATMULR8/C8`, `LIB$ADDPRODUCTC8`, `LIB$DYADSUMR8/C8`, `LIB$SCALARPRODUCTR8/C8` | `GPU$DGEMM`, `GPU$ZGEMM`, `GPU$DSYRK`, `GPU$ZHERK` | same BLAS call, same triangle, same symmetrization after it |
| `LIB$DIAGR8/C8` | `GPU$DSYEVD`, `GPU$ZHEEVD` | input symmetrized and triangle chosen exactly as `LIB_LAPACK_DSYEV`/`ZHEEV` |
| `LIB$GENERALEIGENVALUER8/C8` | `GPU$DSYGVD`, `GPU$ZHEGVD` | as `LIB_LAPACK_DSYGV`/`ZHEGV(D)`, honouring `GENERALEIGENVALUEC8_MODE` |

`GPU$USE` is `.FALSE.` in CPU builds, with `VESPAW_GPU=OFF`, and inside OpenMP parallel
regions. Thresholds in AUTO mode (environment overrides): `VESPAW_GPU_FFT_MIN` (NR*NFFT,
default 65536), `VESPAW_GPU_GEMM_MIN` (arithmetic intensity MNK/(MK+KN+MN), default 256,
set by a Si64 sweep: at 64 the GEMMs sent to the device were slower than 16 host threads, cost 60 s), `VESPAW_GPU_EIG_MIN` (dimension, default 600).
The .prot block lists the thresholds and, per kind, how many calls went to the GPU and
how many stayed on the CPU. Not yet offloaded: the plane-wave FFT with several tasks per
grid (Stage 3, GPU-aware transposes), `LIB$INVERT*` (small matrices), the 17 direct BLAS
calls outside the wrappers (mostly Fock, Stage 3).

Pitfalls met on the way (keep in mind for every new device routine):

- A data clause on an array section (`FOFR(:,I0:I1)`) followed by a compute region that
  names the whole array is a runtime error ("partially present"). Batches are passed to a
  helper routine as whole dummy arrays instead.
- cuBLASLt reads complex `alpha`/`beta` with 16-byte aligned loads. A caller's literal
  `(1.D0,0.D0)` can sit at an 8-byte boundary, and the library then segfaults in host
  code (seen first for one-column products). Complex scalars go through an allocated,
  alignment-checked buffer (`ZAB` in `GPU_MODULE`).

First measurements (V100S, 16 host threads, Si64 PBE, 24 SCF iterations, energies equal to
1e-8 eV, iteration counts unchanged):

| Si64 | CPU (VESPAW_GPU=OFF) | Stage 1 (AUTO) |
|---|---|---|
| complex wave functions | 658 s | 374 s (1.76x) |
| GAMMASUPER | 395 s | 351 s (1.13x) |

With GAMMASUPER the band FFTs go one pair at a time through `PLANEWAVE$SUPFFT`, and each
call moves a full real-space grid across PCIe. That is why the first step of Stage 2 is
the fused local potential below.

**Stage 2, first step: `GPU$VPSI`.** `WAVES_VPSI` (NDIM=1) asks `PLANEWAVE$GPUVPSI` to do
FFT, multiplication with V(r) and inverse FFT in one pass on the device. Only the
plane-wave coefficients and V cross the bus. The GAMMASUPER packing of two real bands
into one complex FFT is copied line by line from `PLANEWAVE$SUPFFT`.

**Stage 2, further steps (2026-12-05), each checked with the FORCE subset (8/8 pass):**

1. Projector cache resident on the device. `WAVES_FULLPRO` keeps `PROCACHEPRO` on the
   device after a rebuild (`GPU$KEEPC8`) and releases it before deallocating
   (`GPU$DROPC8`). The GEMM decision knows when one operand is already there (`GEMMA`,
   `GEMMB`), so <p|psi> and |p><p|psi> move only the wave functions.
2. Subspace eigenproblems on cuSOLVER from dimension 200 (was 600): at n=288 cuSOLVER
   `zhegvd` is about 12x faster than LAPACK `ZHEGV` on 16 threads.
3. `GPU$PROJMIX`: the four projection-coefficient loops of `DAVIDSON_BLOCK_SWEEP`
   (`PD`, `PWORK`) run as one OpenACC kernel each, summing over IC in the same order per
   element. The CPU build keeps its loops.
4. `POTENTIAL_PAIRP`: the atom-pair loop runs on all host threads, in the GPU build only
   (`#IF DEFINED(CPPVAR_GPU)`, OpenMP reduction). The Gaunt table, which grows lazily and
   is not thread-safe, is grown before the parallel region.

Timers added (timing report only): `DAV:SEED`, `DAV:GATHER`, `DAV:HB`, `DAV:RESID`,
`DAV:HD`, `DAV:ORTHO`, `DAV:CANON`, `DAV:SUBMATRIX`, `DAV:SUBEIG`, `DAV:RITZ`,
`DAV:SUBTRACT`, `DAV:TRANSFORM`, `VPSI:GPU`, `FFT:GPU`.

Si64 GAMMASUPER PBE (V100S, 16 host threads), energy -6936.61308212 eV in every row,
iteration count unchanged:

| Build | Wall time | Speedup |
|---|---|---|
| CPU (VESPAW_GPU=OFF) | 404 s | 1.0x |
| Stage 1 (libraries) | 351 s | 1.15x |
| + fused VPSI | 255 s | 1.6x |
| + resident projectors | 225 s | 1.8x |
| + cuSOLVER subspace eigenproblem | 192 s | 2.1x |
| + GPU$PROJMIX | 137 s | 2.96x |
| + threaded PAIRP (GPU build) | 97 s | 4.15x |
| + rotation GEMM, Davidson block on the device | 81 s | 4.96x |

**Stage 2, steps 5-10 (2026-12-06):**

5. `CG_SUBSPACEROTATE` (DAV:SEED, and both rotations of every RMM call) rotated PSI and
   PROJ with an NB*NB loop of whole-array updates on the host. In the GPU build the PSI
   rotation is one `GPU$ZGEMM` and the PROJ rotation one `GPU$PROJMIX`. CPU loop unchanged.
6. Davidson block on the device (`TRES`, kind `DRES`, threshold `VESPAW_GPU_DRES_MIN`
   on NG*NB, default 262144). From the end of DAV:HD to the Ritz step of each sweep,
   PB, HB, OB, D, HD, OD and W live on the device (`GPU$CREATEC8`, `GPU$TODEVC8` of the
   columns in use, timer `DAV:TODEV`). `DAVIDSON_SUBTRACT`, `DAVIDSON_TRANSFORM`,
   `DAVIDSON_SUBMATRIX` and the new `DAVIDSON_SCALARPRODUCT` take a `TDEV` flag and then
   call cuBLAS directly. `PLANEWAVE$SCALARPRODUCTDEV` forms <F1|F2> on the device and
   fetches only the G=0 rows (`GPU$ROWC8`). The GAMMASUPER and GWEIGHT steps are the host
   arithmetic of `PLANEWAVE$SCALARPRODUCT`. Only the new bands return (`GPU$TOHOSTC8`).
   The region must end every sweep: `WAVES_HPSI` and the preconditioner work on host
   copies, and the present-or-copy clauses of the library routines would otherwise read
   stale device data.
7. `PLANEWAVE$SCALARPRODUCT` (both builds): the G=0 correction of GAMMASUPER gathers
   F(NGAMMA,:,:) into a small array first and loops with the column index outside. Same
   operations in the same order, so the CPU build stays bit-identical.
8. `WAVES$FORCE` (GPU build, `GPU$ON()`): |dE/dp> for all atoms as one product
   PSI*DEDPROJ (`WAVES_DEDPRO` with LMNX=NPRO) instead of one thin product per atom,
   each of which streamed the whole PSI array. `DEDPROJ1` in `WAVES_DEDPRO` is now
   allocatable (it was an automatic array, too large for the stack at LMNX=NPRO).
9. `CG_SUBSPACEROTATE`: the PSI rotation goes to the GPU by work volume (`PMIX` on
   NG*NB*NB) instead of arithmetic intensity (see the Si216 notes below).
10. `WAVES_HPSI` on the device (GPU build, NDIM=1, no Fock, no tau term, NG*NB above
   DRES_MIN, and neither PSI nor HPSI already on the device): PSI goes over once, the
   local potential (`GPU$VPSI`), kinetic and bucket terms (`GPU$HPSIKIN`) and the projector
   term (one ZGEMM against the resident projector cache) are added on the device, and HPSI
   comes back once. The host path moved the band block four times and added the kinetic
   term in a single-threaded loop. If the device VPSI declines, the host path runs
   unchanged.

Si64 after steps 5-7 (V100S, AUTO, energies and iterations as on the CPU):

| Si64 case | CPU | GPU | Speedup |
|---|---|---|---|
| GAMMASUPER, Davidson | 404 s | 81 s | 4.96x |
| complex wave functions, Davidson | 662 s | 118 s | 5.6x |
| GAMMASUPER, RMM-DIIS | 204 s | 64 s | 3.2x |

Si216 GAMMASUPER, 20 iterations (NB=486, 30783 plane waves), energy -21596.49974573 eV in
every build (CPU -21596.49974574 eV):

| Si216 build | GPU | Speedup over CPU (5737 s) |
|---|---|---|
| before steps 5-8 | 1152 s | 4.98x |
| steps 5-7 | 827 s | 6.9x |
| steps 5-8 | 802 s | 7.2x |
| steps 5-9 | 600 s | 9.6x |
| steps 5-10 | 551 s | 10.4x |
| steps 5-11 | 416 s | 13.8x |
| steps 5-13 | 333 s | 17.2x |
| steps 5-19 | 294 s | 19.5x |
| steps 5-21 | 287 s | 20.0x |
| steps 5-22 | 270 s | 21.2x |

Step 8 halves W:FORCE (90 s to 56 s). At Si216 the largest remaining item is DAV:SEED
(216 s, 27%), then DAV:HD, DAV:HB, WAVES_ADDPRO and W:FORCE. The host uses 1.5 of
16 cores on average, so the remaining time is mostly single-threaded host code and
transfers.

Sub-timers in `CG_SUBSPACEROTATE` (SR:HPSI, SR:OPSI, SR:SUB, SR:EIG, SR:ROT) put almost
all of DAV:SEED into SR:ROT, the PSI rotation (15 s per call at Si216). It was gated by
the arithmetic-intensity test `GEMM`, which is 239 at NG=15400, NB=486, just below
GEMM_MIN=256, so it ran the host NB*NB loop. That test is meant for choices against a
threaded BLAS call. Against a plain loop the right test is the work volume `PMIX`, as for
the PROJ rotation next to it (step 9). The timing module allows 150 clocks (was 100).
With step 9, DAV:SEED drops from 216 s to 22 s and Si216 from 802 s to 600 s (Si64
unchanged at 81 s). The largest items are now DAV:HD (96 s), WAVES_ADDPRO (87 s, inside
H|psi> and O|psi>), DAV:HB (78 s), W:FORCE (57 s), W:HPSI.VPSI (50 s), W:DENMAT (43 s)
and DAV:TODEV (40 s). Most of this is the band block crossing the bus: H|psi> moves it
in and out for VPSI and again for ADDPRO, O|psi> once more, and DAV:TODEV copies PB, HB
and OB back to the device right after.

Step 10 (Si216): W:HPSI.VPSI 50 s to 23 s, DAV:HB 78 s to 58 s, DAV:HD 96 s to 77 s,
total 551 s. Si64 GAMMASUPER Davidson 81 s to 75 s. FORCE subset (9 cases) passes, with
energies equal to the previous GPU build to 1e-8 eV. The next transfers to remove are
O|psi> (WAVES_ADDPRO, 45 s) and DAV:TODEV (39 s), both of which could reuse the band block
that H|psi> has just put on the device.

Step 11, device-resident Davidson sweep (`TDK` in `DAVIDSON_BLOCK_SWEEP`, GPU build,
NDIM=1, no Fock or tau term). The seven band blocks are created on the device once per
call instead of once per sweep. `WAVES$SETDEVKEEP` switches `WAVES_HPSI` and `WAVES_OPSI`
to a mode in which they read PSI and write HPSI/OPSI on the device and leave the host
copies alone. O|psi> is then one projector GEMM there. The residuals and their norms
(`GPU$RESID`, `PLANEWAVE$COLDOTDEV`), the Teter preconditioner (`GPU$PRECOND`, the same
formula as `CG_PRECONDITION_FULL`), locking and compaction (device column copies) and the
projections of the correction vectors (`WAVES$PROJECTIONSDEV`) run on the device too.
Per sweep only the gathered bands go up and the Ritz vectors come back, and DAV:TODEV
is gone. Si216: 551 s to 416 s (DAV:HD 77 to 34 s, DAV:HB 58 to 20 s, WAVES_ADDPRO 45 to
8 s, RESID 26 to 9 s). Si64 GAMMASUPER 75 s to 64 s. LiMn2O4 Davidson 1141 s to 752 s,
RMM unchanged (507 s). Energies and iteration counts unchanged, FORCE subset 9/9.
The largest items at Si216 are now W:FORCE (57 s), W:DENMAT (44 s), scalar products
(37 s), DAV:HD (34 s), POTENTIAL (30 s), DAV:RITZ (24 s), WAVES_PROJECTIONS (13 s) and
DAV:GATHER (16 s, now including the upload).

Step 12, device-resident RMM-DIIS (`TDK` in `RMM_DIIS_BLOCK_SWEEP`, same conditions as
step 11). For each block of 32 bands the history (XHIST, RHIST) and work arrays stay on
the device. H, O and the residuals use the step-11 tools. The DIIS overlaps of every
active band's residual history come from one kernel (`GPU$RMMBMAT`, with the G=0 and
weight factors of `PLANEWAVE$SCALARPRODUCT` in `PLANEWAVE$RMMBMATDEV`). Only the small
real systems are solved on the host (`RMM_DIIS_ALPHA`, the arithmetic of
`RMM_DIIS_COEFF`), and the extrapolation runs on the device (`GPU$RMMCOMB`). A block goes
up once, and its final vectors (the latest history entry of each band, which is what
the host path stores in PSI) come back once. LiMn2O4 RMM: RMM-SWEEP 241 s to 82 s, total
507 s to 322 s. Si64 GAMMASUPER RMM 55 s to 49 s. Energies and iteration counts
unchanged, FORCE subset 9/9 (with `VESPAW_GPU=FORCE` the small cases take this path too).
What is left in LiMn2O4 RMM is mostly host one-center and hybrid work: NTBOETOT (59 s),
ENERGYTEST:DC (33 s), W:SPHERE (31 s), POTENTIAL (20 s), W:FORCE (18 s).

Step 13, two host loops that grew as NB^2*NPRO. (a) `WAVES_DENMAT` no longer builds the
energy-weighted density matrix EDENMAT, which no routine reads (issue G3). This is the
only step that changes the CPU build, and it changes no result there. (b) In the GPU
build's force path (`TGPUF`, NDIM=1, NBH=NB) the Lagrange term of `WAVES_DEDPROJ`,
DEDPROJ += Lambda^T DO<p|psi>, is one GEMM over all atoms (`WAVES_DEDPROJ0` plus one
ZGEMM, on the device when `GPU$USE('GEMM')` allows) instead of a naive loop over band
pairs for every atom with Lambda rebuilt each time. Si216: W:DENMAT 44 s to 2.5 s,
W:FORCE 57 s to 23 s, total 416 s to 333 s. LiMn2O4 Davidson 752 s to 684 s, RMM
unchanged (its force time is elsewhere). Energies unchanged to 1e-8 eV, FORCE subset 9/9.

Step 14, sub-timers in the one-center and hybrid code: NTBO:UX and NTBO:CV in the
on-site hybrid, DC:RHO, DC:XC, DC:EXPECT and DC:ADDPOT in its double counting
(ENERGYTEST:DC), AUG:RHO, AUG:HARTREE, AUG:XC and AUG:EXPECT in `AUGMENTATION$SPHERE`.
LiMn2O4 RMM on gpu13: NTBO:UX 28 s, AUG:XC 27 s, DC:EXPECT 19 s, DC:XC 12 s, W:FORCE 20 s,
POTENTIAL 17 s.

Step 15, two of these. (a) `LMTO_EXPECT` skips potential components AEPOT(:,LM,:)
that are exactly zero and the radial integrals of a pair when nothing was added. Adding
zero changes nothing, so this holds in both builds and is bit-identical. (b) GPU build
only: the U-tensor contraction of the on-site exchange is two DGEMV per spin with a
permuted copy of U, cached and checked against its size and sum. LiMn2O4 RMM: NTBO:UX
28 s to 4.4 s, DC:EXPECT 19 s to 1.7 s, NTBOETOT 64 s to 28 s. Same energy, 41 iterations,
FORCE subset 9/9.

Step 16, OpenMP over the radial points of the one-center XC (`AUGMENTATION_XC`,
`LMTO_RADXC_WITHCUT`), both builds. Each point writes only its own entries, so results
do not depend on the thread count (gfortran 1 and 8 threads byte-identical to the
original sources). It made the GPU build slower: AUG:XC 25 s to 57 s, DC:XC 15 s to 28 s,
LiMn2O4 RMM 321 s to 349 s. With `schedule(dynamic,4)` and many strided updates of
XDER(IR,:,LM) per point, neighbouring threads kept taking each other's cache lines.

Step 17, the same loops with per-point local copies: each point gathers XVAL(IR,:,LM)
into XV(5,LMRX), accumulates into XD(5,LMRX) and WK with the same expressions in the
same order, and stores once. `schedule(static)` gives each thread one contiguous block
of points. LiMn2O4 RMM: AUG:XC 25 s to 6.4 s, DC:XC 15 s to 3.3 s, W:SPHERE 31 s to
13 s, NTBOETOT 28 s to 17 s, total 321 s to 258 s (11.6x). Davidson 684 s to 588 s
(15.9x). Same energies, iterations and gap.

Step 18, the density of complex wave functions on the device (`WAVES_DENSITYDEV`,
GPU build, NDIM=1). The batches of 32 bands are created on the device, so `GPU$PWFFT`
(present-or clauses) writes psi(r) there, and each point adds the bands of a batch in
the same order with the same expressions as `WAVES_DENSITY`. Only RHO returns to the
host. If the FFT ran on the host instead, the counter `GPU$NPWFFT` is unchanged and the
batch is uploaded. LiMn2O4 RMM: W:RHO 12.9 s to 1.2 s, total 258 s to 246 s (12.2x).
Davidson 588 s to 572 s (16.4x). Si216 (GAMMASUPER, other branch) 312 s.

Step 19, the same for GAMMASUPER (`GPU$SUPRHO` behind `PLANEWAVE$GPUSUPRHO`, the TSUPER
branch of `WAVES_DENSITY`). Bands are packed in pairs on the device exactly as in
`PLANEWAVE$SUPFFT('GTOR')` (the packing of `GPU$VPSI`), one batched cuFFT per chunk,
and each point adds F(B)*psi_B(r)**2 in ascending band order, skipping F(B)=0, as the
host loop does. Si216: W:RHO 17.9 s to 1.2 s, total 312 s to 294 s (19.5x). Si64
GAMMASUPER Davidson 64 s to 42 s (9.6x). Energies identical, same iterations, FORCE
subset 9/9 (on gpu18).

Step 20, force sub-timers (F:DEDPROJ, F:DEDPRO, F:ATOMS). LiMn2O4 RMM W:FORCE 19.5 s
splits into 4.2, 8.1 and 7.1 s, so no single part is worth a device port yet.

Step 21, `CG_SUBSPACEROTATE` device-resident (GPU build, `WAVES$DEVHPSIOK`, NBH=NB).
RMM calls it at the start and end of every sweep and Davidson once, with all NB bands.
PSI is uploaded once, H|psi> and O|psi> are formed in keep mode, SUBH and SUBO with
`PLANEWAVE$SCALARPRODUCTDEV`, and PSI stays on the device for the rotation GEMM.
LiMn2O4 RMM: SR:HPSI+SR:OPSI+SR:SUB 32 s to 11 s, total 246 s to 224 s (13.4x).
Davidson 572 s to 550 s (17.0x), Si64 RMM 49 s to 31 s (6.6x), Si216 294 s to 287 s
(20.0x). Energies, iterations and gaps identical.

Step 22, force path on the device (GPU build). `WAVES_DEDPRODEV` forms |dE/d<p|> of
all atoms with one ZGEMM into an array created on the device, and the TINV average
0.5*(F(G)+F*(-G)) runs there too (`GPU$INVAVG`, one thread per G,-G pair from both
old values, so no copy is needed). `GPU$PROFORCE` then does the G sums of
`WAVES_PROFORCE` for every projector at once (one gang per projector, vector reduction
over G, GAMMASUPER weight 2 except at G=0), and only 3 forces and 7 stress sums per
projector come back. The host adds them per atom. The switch is the size of the array
kept on the device (`DRES`), not the arithmetic intensity of the product: with the
intensity test LiMn2O4 (NPRO about 700, NB=244) stayed on the host. W:FORCE: Si216 22.8 s
to 3.4 s, LiMn2O4 RMM 19.4 s to 6.5 s, Davidson 32 s to 10.6 s. Totals: Si216 287 s to
270 s (21.2x), LiMn2O4 RMM 224 s to 209 s (14.3x), Davidson 550 s to 527 s (17.8x).
Energies, iterations and gaps identical, and the printed forces of every atom
identical to step 21 in all digits (Si216 and LiMn2O4). Subset 9/9 with
`VESPAW_GPU=FORCE`, which takes this path in the force and stress checks of si_forces,
si8_gammasuper and si_hybrid.


Step 23, Fock exchange no longer switches off the device H|psi> paths. `FOCK$APPLYDEV`
applies ACE on the device (XI_PW kept there until the next W build, `FOCK_DROPACE`
before it is freed). It takes an explicit flag, not a presence test, because in the
Davidson keep-mode fallback HPSI is present on the device but valid on the host.

Step 24, compensation charges of the Fock pair densities as matrix products (GPU build).
C(G,(R,LM)) = (-i)^L exp(-iKR) Y_LM F_L is built once per pair set on the device
(`GPU$FOCKCMAT`, rebuilt when the set or the positions change), so `FOCK_ADDCOMP` and
`FOCK_ADDQL` become RHOG += C Q^T/Omega and `FOCK_COMPPROJ` becomes X^T = C^H W.
These three single-threaded loops were the whole cost of HSE06 on Si64 (FOCK$FORCE alone
ran for more than 98 min in one call).

Step 25, the whole pair loop on the device. `FOCK_APPLYEXACTDEV` keeps the snapshot PHIR
on the device (`FOCK_PHIRDEV`, dropped by `FOCK_PHIRSTALE` at every snapshot), runs the
FFTs in place (`PLANEWAVE$FFTDEV`) and forms the pair densities and the accumulation in
device kernels (`GPU$FOCKRHO`, `GPU$FOCKACC`, phase exp(iG0r) evaluated directly). Only the
projections and the multipoles cross to the host. `FOCK$FORCE` does the same per pair block
(`PAIRBLOCKDEV`, energy and kernel-stress sums as device reductions, Z accumulated there).
Gate `FOCK_DEVPAIROK`: one task holds the whole Fock grid, the snapshot fits in 8 GB and
every set passes the CMATF size test.

Step 26, the angular-quadrature one-center XC (`AUGMENTATION_XC_NSPH`, used by HSE for the
short-range wPBE) threaded over radial points, both builds. Each radius sums its angular
points in the original order, and one serial call initializes the functional tables
first.

Step 27, input keyword `!CONTROL!GENERIC:FORCESTEP='EVERY'|'FINAL'` (default 'EVERY',
unchanged behaviour). Forces were computed in every SCF step even with FORCES=F. With
'FINAL' and the atoms at rest, the wave-function and Fock force terms run only in the last
step, which the driver already runs after convergence and whose forces are reported.
The Lagrange multipliers keep being set every step, because the occupations use them.
Moving atoms always get forces every step, and STRESS=T still runs the force block every
step. 'FINAL' against 'EVERY' with STRESS=F: identical energies, iterations, gaps and final
forces in 20 runs (si_forces, si_hybrid incl. HSE06, nio_pbe0r), finite-difference force
checks pass. Two runs differ only in the sign of zero force components below 5e-7 eV/A.

Step 28, XC energy of the core density cached per species (`AUGMENTATION_COREXC`, both
builds). It is reused only after two computations gave the same bits and while the core
density and every functional setting (`DFT$XCKEY`) are exactly equal. Also a `W:MIXER`
timer.

Si64 HSE06 (64 atoms, DAV + VARIATIONAL, restart from PBE, 10 iterations, energy
-6923.99068298 eV and gap 1.3304 eV in every build):

| build | s per SCF iteration |
|---|---|
| step 22 (Fock on the CPU) | about 3100 |
| step 24 | 122 |
| step 25 | 60 |
| step 26 | 21.3 |
| step 27, FORCESTEP='FINAL' | 17.3 |
| step 28 | 15.5 |

Remaining per iteration: one-center XC 5.1 s (CPU, 16 threads), Fock pair loop 4.3 s.
An Nsight Systems profile shows the pair loop bound by the two compensation-charge
products (zgemm, about 3.5 s per iteration). They are tall and skinny (K = number of G
vectors, 16 columns per pair block), so stacking several occupied orbitals per product is
the next step there. FFTs and the element-wise kernels are below 10% of it.

Pinned host memory (`-gpu=mem:separate:pinnedalloc`, which replaces the deprecated
`-gpu=pinned`) speeds up Si64 by 15% (GAMMASUPER Davidson 81 s to 69 s, complex
Davidson 118 s to 100 s, same energies), but it slows Si216 from 802 s to 962 s: every
large temporary ALLOCATE becomes a page-locked allocation, and W:HPSI.VPSI went from 50 s
to 161 s. The deprecated `-gpu=pinned` does the same (Si216 873 s). It is not the default. Pinning only the long-lived arrays is the better route.

CPU build identity (gfortran, single thread, four cases, two runs of each build): 14 of 16
energies are bit-identical between the original and the GPU-ready sources. The other two
are the L-BFGS cell and stress relaxations, which the original sources do not reproduce
from one run to the next either (lbfgs_cell -216.80482064 and -216.80481997 eV).
Repeated after step 10: the same 14 identical, and both lbfgs values again occur with
the original sources (issue G2 below). After step 11: 15 of 16 identical, lbfgs_cell
gave -216.80482067 eV in both runs (original sources -216.80482064 in both runs this
time). The step-11 branches cannot run in a CPU build, so this is issue G2 again.
After step 13 (which changes the CPU build by skipping EDENMAT): pbesl0r_atom, si8_gamma
and si8_gammasuper, four runs of each tree alternating, all eight outputs byte-identical.
Two earlier jobs had shown a single difference each in the second of two back-to-back
runs of the new tree (pbesl0r_atom 4e-10 Ha, then rmm_var 1e-11 eV, a different case each
time, the first run identical both times). The four-repeat job did not reproduce them.
A six-repeat job of the full single-thread suite (det7) settled where they come from: the
original sources gave the common output in 4 of 6 runs and differed in the other two
(pbesl0r_atom -9.7596683274 instead of -9.7596683270 Ha, and rmm_var by 1e-11 eV),
while the GPU-ready tree after step 16 gave byte-identical output in all 6 runs. The
last-digit jitter is in the original code (issue G4 below), not in the port.
After step 22 (det9: pbesl0r_atom, si8_gamma, si8_gammasuper, si_forces, nio_pbe0r, three
runs of each tree alternating, energies, forces, stress and dE/deps): the GPU-ready tree
gave the common output in 3 of 3 runs, and the original sources in 2 of 3 (one dE/deps
trace 3e-11 off, issue G4 again).
With 8 threads the full suite differs by up to 1e-8 eV between runs of the same build.

Si216 GAMMASUPER cold start does not converge in 60 iterations in either build (residual
flat at 0.80, energy oscillating by about 8 eV), so it is benchmarked over a fixed 20
iterations. CPU and GPU builds follow the same trajectory to 1e-8 eV.

### Stage 2: GPU-resident wave-function solvers (3-4 months)

- Wave functions, H|psi>, O|psi>, projections <p|psi>, projector functions per k-point and
  the Davidson/RMM work arrays stay on the device across a whole k-point solve.
- H|psi> on the device: kinetic, V(r) psi via cuFFT, tau term for SCAN/r2SCAN
  (TSCANDELOC), nonlocal |p>dH<p| and O as ZGEMMs, ACE Fock term as two ZGEMMs.
- Davidson (`DAVIDSON_BLOCK_SWEEP`, `DAVIDSON_SUBMATRIX`, `DAVIDSON_SUBTRACT`,
  `DAVIDSON_TRANSFORM`), RMM-DIIS (`RMM_DIIS_BLOCK_SWEEP`, `RMM_DIIS_COEFF`), the
  subspace rotation (`CG_SUBSPACEROTATE`) and orthogonalization (Gram-Schmidt, the
  ORTHO_X/Y paths) on the device with the same arithmetic as the CPU code. Subspace
  eigenproblems on cuSOLVER above a size threshold, otherwise copied to the host.
- Gamma-point (GAMMASUPER, TINV) real paths kept real on the device.
- Density and tau accumulation from the device-resident wave functions.
- **Accept:** suite green at FORCE, same iteration counts, and on the stage-2 benchmark
  set (Sec. 7) >= 5x over a full CPU node for >= 100 atoms on the target GPU, measured on
  whole SCF runs, not kernels.

### Stage 3: full GPU (6-12 months)

- Fock exchange: pair-density FFT loop (`FOCK_APPLYEXACT`), W build, ACE, Fock forces and
  stress on the device, with the existing q-batching.
- PAW one-center terms: `WAVES$SPHERE` (radial XC incl. meta-GGA, Hartree), on-site hybrid
  NTBO machinery (PBE0r/SCAN0r/r2SCAN0r), DFT+U, SOC, as batched per-atom device kernels.
- Potential and density on the grid (XC on the FFT grid, Hartree, pseudo-core),
  `WAVES_VOFRHO`, symmetrization.
- Mixer (VARIATIONAL default, Pulay, Anderson, Kerker filter) operating on device arrays.
- Forces and stress (`WAVES_PROFORCE`, stress contributions) on the device.
- GPU-aware MPI for the plane-wave distribution inside a k-group (Sec. 4.3) and k-groups
  across GPUs and nodes.
- **Accept:** a full SCF step without host round trips of grid- or band-sized arrays,
  multi-GPU scaling measured on 1, 2, 4 and 8 GPUs, and the 5-10x target met on the
  validation set (Sec. 7) including hybrids.

## 6. Correctness checks run at every stage

1. gfortran CPU build: full suite bit-identical to dev HEAD (rule 2).
2. GPU build, `VESPAW_GPU=OFF`: full suite green.
3. GPU build, `VESPAW_GPU=FORCE`: full suite green, iteration counts compared with CPU
   (a small script diffs the counts from the two .prot files).
4. `compute-sanitizer --tool memcheck` and `racecheck` on si8_gamma, si_soc, nio_pbe0r.
5. MPI: 2 and 4 ranks, k-point and plane-wave distributions, against serial.
6. Restart compatibility: a restart file written by a GPU run continues on CPU and back.

## 7. Validation and benchmark set (systems we study)

| System | Atoms | Functional | Why |
|---|---|---|---|
| Si64, Si216 (Gamma) | 64, 216 | PBE | Clean scaling reference, comparable to published codes |
| NiO AFM supercell | 64 | PBE0r, SCAN0r, PBE+U | Our on-site hybrids, spin polarization, TM d states |
| LiMn2O4 (charge ordered) | 56 | PBE0r, SCAN0r | Production system, Jahn-Teller order, hard SCF |
| Rutile TiO2 + polaron | 96 | PBE0r, SCAN0r | Large cell, localized state |
| CaMnO2.75 | 19 (2×2×2 k) | PBE0r | Vacancy-ordered oxide, energy-materials paper |
| Si64 | 64 | HSE06 | Plane-wave Fock on the GPU |
| MgO / NiO | 8 / 4 | SCAN, r2SCAN | Meta-GGA with orbital tau |

Timing protocol: whole SCF runs from the same restart file, same convergence threshold,
CPU reference on all cores of the same node (best OMP/BLAS/MPI split measured, not
assumed), GPU runs with one rank per GPU. Report wall time, iterations and energy
difference. Production cutoffs and setups from the published runs.

Results so far (JUSTUS 2, one V100S against 16 threads of the same node, same binary with
`VESPAW_GPU=OFF` for the CPU column, warm start from the same restart file):

| System | Solver | CPU | GPU | Speedup | Iterations | Energy (eV) CPU / GPU | Gap |
|---|---|---|---|---|---|---|---|
| Si216 GAMMASUPER, 20 it | DAV | 5737 s | 270 s | 21.2x | 20 / 20 | -21596.49974574 / ...73 | |
| Si64 GAMMASUPER | DAV | 404 s | 42 s | 9.6x | 24 / 24 | -6936.61308212 both | |
| LiMn2O4 JT, PBE0r, 50 Ry, NB=244 | DAV+VAR | 9363 s | 527 s | 17.8x | 67 / 67 | -59751.13742963 / ...64 | 1.0238 eV both |
| LiMn2O4 JT, PBE0r, 50 Ry, NB=244 | RMM+VAR | 2995 s | 209 s | 14.3x | 41 / 41 | -59751.13741403 both | 1.0238 eV both |
| Si64 GAMMASUPER | RMM | 204 s | 31 s | 6.6x | 23 / 23 | -6936.61308195 both | |
| CaMnO2.75, PBE0r, 19 atoms, 2x2x2 k, spin | RMM+VAR | 1465 s | 272 s | 5.4x | 31 / 31 | -20277.30246684 both | 0.5760 eV both |
| CaMnO2.75, PBE0r, 19 atoms, 2x2x2 k, spin | DAV+VAR | 3308 s | 502 s | 6.6x | 41 / 41 | -20277.30249500 both | 0.5765 eV both |
| NiO AFM-II 64 atoms, PBE0r, Gamma | RMM+VAR | 765 s | 136 s | 5.6x | 15 / 15 | -48402.42048585 both | 3.3249 eV both |
| NiO AFM-II 64 atoms, PBE0r, Gamma | DAV+VAR | 1206 s | 182 s | 6.6x | 16 / 16 | -48402.42048478 both | 3.3250 eV both |
| Rutile TiO2 96 atoms + 1e polaron, PBE0r, 30 it | DAV+VAR | 9249 s | 676 s | 13.7x | 30 / 30 | -79145.18146135 both | 0.1623 eV both |

GPU column: step-22 build (gpu22) for Si216, LiMn2O4 and CaMnO2.75, Si64 rows earlier
builds (gpu10, gpu11). CaMnO2.75 is the smallest problem of the set (NB=104 per k and
spin, 16 k-spin blocks), so per-call overheads weigh more. It still gains 5-7x, and its
energies agree with the October references (RMM -20277.30246450, DAV -20277.30249797 eV)
to 3e-6 eV, with setups that changed since. The CPU
column is the original host path. Step 13 (a) also shortens CPU runs, which is not
included there. With the step-10 build (gpu9) LiMn2O4 took 1141 s
(Davidson) and 510 s (RMM), with the same energies. The charge order and gap (1.02 eV) are those of the
October production run. The October Mac (arm64) references are -59751.13741907 eV in
67 iterations (DAV) and -59751.13729430 eV in 38 iterations (RMM). Here CPU and GPU agree
with each other to 1e-8 eV and in the iteration count, so the small difference to the Mac
numbers is the platform, not the GPU. The RMM speedup is lower because RMM spends a larger
share in the one-center hybrid terms and the mixer, which are still on the host (Stage 3).

Full regression suite with `VESPAW_GPU=AUTO` (step-9 build, and again with the step-22 build): 22 of 25. The failures are
the two YAML cases (ASE not installed on JUSTUS) and NiO dav_coldseed, which is issue G1
and fails in the nvfortran CPU build as well.

## 8. Order of work and checkpoints

1. Stage 0 on JUSTUS 2 once nvfortran is installed. Checkpoint: suite green, nvfortran.
2. Stage 1. Checkpoint: profile of Si64 and NiO-PBE0r on GPU, decision on which stage-2
   pieces come first.
3. Stage 2 in the order H|psi> -> Davidson -> RMM -> density. Checkpoint after each:
   suite + benchmark set.
4. Stage 3 in the order Fock -> one-center + on-site hybrid -> grid potential -> mixer ->
   forces/stress -> GPU-aware MPI, each re-profiled before it starts.

Each stage is its own dev branch, merged into dev only when its acceptance list is met.

## 9. Physics issues found on the way (not fixed in GPU work)

Found during the port:

- **G1 (variational mixer stop, pre-existing).** A step is accepted when its residual is
  lower than the last accepted one even if its energy is higher (`TACCRES` in
  `MIXER_VARIATIONAL`), and the residual criterion can then stop the run on that step. In
  NiO `dav_coldseed` with nvfortran the last step rose by 0.23 meV and the run stopped
  0.32 meV (12 µHa) above the minimum every other optimizer reaches, with
  `RESIDUAL OR ENERGY CHANGE` as the reason. gfortran's rounding path happens to land at the
  minimum. Not a compiler bug: any build can meet it. It is the kind of false convergence
  the certification tests catch, so it should be fixed on dev (for example stop only on an
  energy-accepted step, or report the best accepted energy) with its own test, not here.

- **G2 (si_relax not reproducible, pre-existing).** With gfortran on one thread, the
  regression case si_relax gives lbfgs_cell -216.80482064 or -216.80481997 eV and
  lbfgs_stress -216.80195796 or -216.80195794 eV from run to run of the unchanged
  sources, with the same 72 and 50 iterations. Every other case is bit-reproducible, so
  something in the L-BFGS cell path probably reads uninitialized memory. Not a GPU issue.

- **G3 (unused energy-weighted density matrix, latent bug, pre-existing).** `WAVES_DENMAT`
  builds EDENMAT = <p|psi> Lambda f <psi|p> for every atom, an O(NB^2*LMNX) loop that took
  44 of 416 s in the Si216 GPU run. The only consumer is `AUGMENTATION$SPHERE`, which
  declares the argument and never reads it, so no energy, force or stress depends on it.
  In the non-packed branch (every case except the TINV half-packed one) FUNC is not reset
  for each IB1 and keeps adding the previous bands' terms, starting even from the last
  FUNC of the density-matrix loop, so the matrix itself is wrong. Present since the
  baseline (inherited). The loop is now skipped (`TEDENMAT=.FALSE.`, EDENMAT returned as
  zero), which changes no result in either build. Fix the reset before EDENMAT is ever
  used.

- **G4 (last-digit jitter on one thread, pre-existing).** The original sources, built with
  gfortran and run on one thread, occasionally change the last printed digit of a case
  from one run to the next (det7: 2 of 6 full-suite runs, pbesl0r_atom 4e-10 Ha, rmm_var
  1e-11 eV, a different case each time). Far below every tolerance, but it means single
  rare byte differences in identity checks must be compared against repeated runs of the
  original sources before they are blamed on a change. Likely the same cause as G2.
