[Home](./index.md) | **Tutorial** | [How-To](./howto.md) | [Fundamentals](./fundamentals.md) | [GPU & Scaling](./gpu.md) | [Reference](./reference.md) | [Contributing](./contribution.md)

---

# Getting Started: A Step-by-Step Tutorial

This tutorial walks through installing VESPAW (via `./install.sh`, manual CPU/MPI compilation, or the NVIDIA CUDA backend), verifying the build with the regression suite, and running your first calculation.

---

## System Requirements

*   **Required:** A Fortran compiler (`gfortran` 13 to 15 tested), BLAS/LAPACK (`OpenBLAS` or Intel MKL), `FFTW3`, and `HDF5` with Fortran interfaces.
*   **Optional:** MPI library (`mpif90` / Open MPI) for parallel runs, Python 3 (for `testsuite/`, YAML frontend, and the Python API), and the NVIDIA CUDA Toolkit (`nvcc`, `cuFFT`, `cuBLAS`, `cuSOLVER`) for GPU acceleration.

| Platform | Tested Compiler & Libraries | Parameter File |
|---|---|---|
| Linux (`x86_64` / `arm64`) | `gfortran`, OpenBLAS, FFTW3, HDF5 Fortran, Open MPI | `arch/parms.x86_64` / `arch/parms.arm64` |
| NVIDIA CUDA GPU Nodes | `gfortran`, OpenBLAS, FFTW3, HDF5, Open MPI + CUDA Toolkit | `arch/parms.linux_gfortran_cuda` |
| macOS (Apple Silicon) | Homebrew `gcc`, `openblas`, `fftw`, `hdf5`, `open-mpi` | `arch/parms.arm64` |
| macOS (Intel) | `ifort` + MKL or Homebrew `gcc` | `arch/parms.osx_ifort_mkl` / `parms.x86_64` |
| HPC Clusters (e.g., JUSTUS 2) | Loaded environment modules | `./install.sh --system` |

---

## Step 1: Installation

### Option A: One-Command Install (Recommended)

`install.sh` requires no administrator privileges. On macOS it uses Homebrew; on Linux it installs an isolated conda-forge toolchain via micromamba inside `~/.vespaw` (or uses loaded cluster modules with `--system`).

```sh
git clone https://github.com/u-gajera/VESPAW.git
cd VESPAW
./install.sh                          # installs toolchain (if needed), builds serial + MPI, runs demo
export PATH="$HOME/.vespaw/bin:$PATH"
vespaw doctor                         # verify executables, MPI, setups, and Python API
```

Common `./install.sh` options:
*   `--toolchain system` (or `--system`): use compilers and libraries already loaded via cluster `module load`.
*   `--prefix DIR`: install into `DIR` instead of `~/.vespaw`.
*   `--no-mpi`: build only the serial binary.
*   `--no-test`: skip the closing regression check.
*   `--stage env|build|install|test`: re-run a single installation stage.

### Option B: Manual CPU & MPI Build

On Debian/Ubuntu systems, system packages provide all CPU prerequisites:

```sh
sudo apt install gfortran libopenblas-dev libfftw3-dev libhdf5-dev libopenmpi-dev openmpi-bin autoconf
export LIBRARY_PATH="/usr/lib/x86_64-linux-gnu/hdf5/serial:$LIBRARY_PATH"
export LD_LIBRARY_PATH="/usr/lib/x86_64-linux-gnu/hdf5/serial:$LD_LIBRARY_PATH"
```

Select the closest parameter file in `arch/`, configure, and compile:

```sh
./configure --with-parmfile=arch/parms.x86_64
make -j8 fast_new            # serial binary -> bin/<arch>/vespaw_fast.x
make -j8 fast_parallel_new   # MPI binary    -> bin/<arch>/vespaw_fast_mpi.x
make scripts                 # CLI launcher  -> bin/<arch>/vespaw

export PATH="$PWD/bin/<arch>:$PATH"
export VESPAW_POT_DIR="$PWD/potentials"
```

### Option C: Building with NVIDIA CUDA GPU Support

To compile VESPAW together with `src/vespaw_gpu_backend.cu` (linking `-lcudart -lcufft -lcublas -lcusolver`), use `arch/parms.linux_gfortran_cuda`:

```sh
./configure --with-parmfile=arch/parms.linux_gfortran_cuda
make -j8 fast_new
make -j8 fast_parallel_new
make scripts
```

By default `NVCCFLAGS` uses `-arch=native` for the GPU on the build host. To produce a portable fat binary spanning Ampere (A100), Hopper (H100), and Blackwell (GB10), export `VESPAW_CUDA_ARCH` before configuring:

```sh
export VESPAW_CUDA_ARCH="-gencode arch=compute_80,code=sm_80 -gencode arch=compute_90,code=sm_90 -gencode arch=compute_120,code=sm_120 -gencode arch=compute_120,code=compute_120"
./configure --with-parmfile=arch/parms.linux_gfortran_cuda
make -j8 fast_new fast_parallel_new
```

If your MPI stack is CUDA-aware (Open MPI + UCX/GDR or MVAPICH2-GDR), you may optionally add `-DCPPVAR_MPI_CUDA_AWARE` to `CPPFLAGS`.

---

## Step 2: Verify the Installation

Run `vespaw doctor` followed by the quick smoke cases (`pbe_atom` and `si8_gamma`, testing Davidson, RMM-DIIS, CG, and Car–Parrinello MD serially and with 2 MPI tasks):

```sh
vespaw doctor
python3 testsuite/run.py pbe_atom si8_gamma
```

Expected summary line:

```text
2/2 regression cases passed
```

To run the full 23-case regression suite (functionals, DFT+$U$, local & plane-wave hybrids, SOC, forces, relaxation, symmetry, YAML) or validate 4-rank MPI and forced GPU execution:

```sh
python3 testsuite/run.py                                  # full suite (~2 h on an 8-core laptop)
VESPAW_REGRESSION_NP=4 python3 testsuite/run.py           # verify 4-rank MPI parity
VESPAW_GPU_FORCE=1 python3 testsuite/run.py si8_gamma si_hybrid si_tscan
```

---

## Step 3: Your First Calculation

1. **Generate a structure file (`.strc`)** from any ASE-supported format (POSCAR, CIF, XYZ) using setups from `potentials/`:

```sh
vespaw convert POSCAR si.strc \
    --species-from potentials/si_ndlss_v0.strc-species \
    --kdiv 4 4 4 --empty 4
```

2. **Create a minimal control file (`si.cntl`)** using the default variational SCF (`MIXER='VARIATIONAL'`) and Block Davidson eigensolver (`OPTIMIZER='DAV'`):

```text
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T FORCES=T STRESS=T !END
  !FOURIER EPWPSI=25. CDUAL=2.0 !END
  !DFT TYPE='PBE' !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T EDIFF=1.E-8 !END
  !HDF5OUT READ=T FILE='results.h5' !END
!END
!EOB
```

3. **Run VESPAW** (serial CPU, MPI, or GPU-accelerated):

```sh
# GPU-enabled run (auto-tunes on first launch)
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 vespaw si.cntl

# Pure CPU run with OpenMP/OpenBLAS threads
VESPAW_USE_GPU=0 OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10 vespaw si.cntl

# Pure MPI CPU run (pin OpenBLAS to 1 thread per rank)
VESPAW_USE_GPU=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpirun -np 4 vespaw si.cntl
```

4. **Inspect the output:**
   * `si.prot`: structured report in eV, Å, and GPa (energies, SCF history, eigenvalues, charges, magnetic moments, forces, stress, wall timings).
   * `si.log`: detailed diagnostic log of every SCF step and line search.
   * `si.rstrt`: binary checkpoint for `START=F` restarts.
   * `results.h5`: structured HDF5 output for the Python API.

---

## Step 4: Known Build & Cluster MPI Issues

*   **Always pin BLAS threads under MPI:** Each MPI rank spawns its own OpenBLAS thread pool if `OPENBLAS_NUM_THREADS` is unset, causing severe oversubscription. Set `OPENBLAS_NUM_THREADS=1` (and `OMP_NUM_THREADS=1` for pure MPI CPU runs).
*   **`Permission denied` running `f90pp`:** `config.status` can clear the executable bit on `bin/<arch>/f90pp`. Run `chmod +x bin/<arch>/f90pp` after `./configure` or `./config.status`.
*   **Edits to `build/Makefile_bare.in` have no effect:** `config.status` only updates top-level makefiles, not copies inside `bin/<arch>/Objects/<mode>/`. Re-run the full `./configure --with-parmfile=...` command.
*   **Cluster MPI stops in `LIB_LAPACK_ZHEGV` or `WAVES_CHOLESKYORTHO`:** On nodes where Open MPI routes intra-node communication over `libfabric`/`ofi` (observed on bwHPC JUSTUS 2), ranks can diverge on identical matrices. For single-node MPI jobs, force shared-memory transport before `mpirun`:

```sh
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm
```
