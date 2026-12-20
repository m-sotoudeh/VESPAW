[Home](./index.md) | [Tutorial](./tutorial.md) | **How-To** | [Fundamentals](./fundamentals.md) | [GPU & Scaling](./gpu.md) | [Reference](./reference.md) | [Contributing](./contribution.md)

---

# How-To Guides & Worked Recipes

Practical task-oriented guides for running VESPAW via the CLI, YAML frontend, and Python API, along with tested input decks from `examples/tutorial/` and `testsuite/`.

---

## The `vespaw` Command Dispatcher

The `vespaw` wrapper selects the serial or parallel binary automatically when executed under `mpirun`, `mpiexec`, or `srun`, and routes commands by extension:

| Invocation / Extension | Purpose |
|---|---|
| `vespaw name.cntl` | Main SCF, molecular dynamics, or L-BFGS relaxation calculation |
| `vespaw name.dcntl` / `.dpcntl` | Density-of-states calculation / DOS plotting |
| `vespaw name.bcntl` | Band-structure post-processing |
| `vespaw name.pcntl` / `.gcntl` | Pre-optimizer / grab post-processor |
| `vespaw run file.yaml` | Validate YAML input, generate `.cntl`/`.strc`, and run |
| `vespaw convert ...` | Import CIF, POSCAR, or XYZ via ASE into `.strc` |
| `vespaw doctor` | Verify executables, MPI, libraries, and PAW setup library |

Other legacy CP-PAW utilities (`strc`, `tostrc`, `toxyz`, `tra`, `wave`, `murnaghan`, ...) live in `bin/<arch>/vespaw_<name>.x`.

---

## Using YAML Input (`vespaw run`)

For standard plane-wave runs, a concise YAML file replaces writing `.cntl` and `.strc` manually. Any keyword not exposed in the schema can be passed directly through the `raw:` tree (validated strictly by `python/vespaw/yaml_input.py`):

```yaml
vespaw:
  schema: 1

system:
  structure: POSCAR

electronic:
  xc:
    functional: PBE        # PBE, PBEsol, SCAN, R2SCAN, PBE0, HSE06, SCAN0, PBE0R, PBE-SL0R
  basis:
    wavefunction_cutoff: 25 Ry
  kpoints:
    mesh: [4, 4, 4]

scf:
  max_iterations: 100
  diagonalizer:
    method: davidson       # davidson | rmm-diis | cg

ions:
  mode: static             # static | relax

raw:
  FOURIER:
    CDUAL: 2.5
  MERMIN:
    READ: false
```

Run with `vespaw run input.yaml` (see runnable examples in `testsuite/yaml_frontend/` and `testsuite/yaml_raw/`).

---

## Using the Python API

Install the Python package (`pip install -e python/`), add `!HDF5OUT READ=T FILE='results.h5' !END` to `!CONTROL`, and drive calculations directly from scripts or notebooks:

```python
from vespaw import Calculation

calc = Calculation("foo.cntl", env={"OPENBLAS_NUM_THREADS": "1"})
result = calc.run()

print("Energy (eV):", result.energy)
print("Band gap (eV):", result.gap)      # None without eigenvalues; check result.is_metal
print("Max force (eV/A):", abs(result.forces).max())
print("Git revision:", result.provenance["git_revision"])
```

`Calculation.run()` leaves your original input files untouched and writes a `run.json` provenance record next to `results.h5`. For YAML inputs, use `vespaw.yaml_input.prepare_run(yaml_path)` to validate and obtain a configured `Calculation`.

---

## Task-Oriented Calculation Recipes

### 1. Molecules & Slabs: L-BFGS Relaxation & Dipole Correction

For molecules or slabs with large vacuum boxes (e.g., 10–18 Å), use `DIPOLECORR=T` (vacuum normal along the 3rd lattice vector). Because variational Hamiltonian minimization leaves a $\sim 10^{-5}\text{ Ha}$ density-tail noise floor across geometries in large vacuum, use `MIXER='PULAY'` for clean L-BFGS atomic force convergence (`0.004 eV/Å` on H₂O), or lower `MIXG0SQ=0.1` when running static `MIXER='VARIATIONAL'`.

```text
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T FORCES=T !END
  !FOURIER EPWPSI=60. CDUAL=2.0 !END
  !DFT TYPE='PBE' DIPOLECORR=T !END
  !PSIDYN OPTIMIZER='DAV' MIXER='PULAY' SAFEORTHO=T STOP=T !END
  !RDYN OPTIMIZER='LBFGS' FMAX[EV/AA]=0.01 MAXSTEP[AA]=0.2 STOP=T !END
!END
!EOB
```

To relax unit-cell parameters jointly with atomic positions under external pressure or stress:

```text
  !CELL MOVE=T CONSTRAINTTYPE='FREE' P[GPA]=0.0 SMAX[GPA]=0.05 STOP=T !END
```

*(Note: `!RDYN OPTIMIZER='LBFGS'` does not currently support `!CONSTRAINTS`, and cell relaxation leaves a small Pulay stress at low cutoffs—re-evaluate static total energies at a higher cutoff once relaxed.)*

### 2. Metallic Systems (Finite-Temperature Mermin Occupations)

Enable finite-temperature Mermin smearing via `!MERMIN` and set `SAFEORTHO=F` so fractional occupations can adjust during optimization:

```text
!CONTROL
  !GENERIC NSTEP=500 DT=5.0 NWRITE=1000 START=T !END
  !FOURIER EPWPSI=30. CDUAL=2.0 !END
  !DFT TYPE='PBE' !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=F STOP=T !END
  !MERMIN T[K]=1000. ADIABATIC=T STOP=T !END
!END
!EOB
```

### 3. Antiferromagnetic Transition-Metal Oxides & DFT+$U$

For antiferromagnetic crystals such as NiO, break magnetic symmetry on cold start with an initial orbital potential (`!ORBPOT`, then disable with `!ORBPOT_OFF` on restart; see `testsuite/nio_afm`), set `NSPIN=2` in `!OCCUPATIONS`, and define Dudarev Hubbard parameters inside `!STRUCTURE!SPECIES` in `.strc`:

```text
!DFTU L=2 U[EV]=6.3 J[EV]=0.0 !END
```

### 4. On-Site Local Hybrids (`PBE0r` and `PBE-SL0r`)

Evaluate exact exchange strictly inside natural tight-binding orbitals (`!NTBO`) at nearly semilocal cost (ideal for 100-atom oxides):

```text
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T !END
  !FOURIER EPWPSI=30. CDUAL=2.0 !END
  !DFT TYPE='PBE'
    !NTBO MODUS='HYBRID' HFWEIGHT=0.25 DCTYPE='SCANL' K2=-0.25 SCALERCUT=2. !END
  !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T !END
!END
!EOB
```

*   Omit `DCTYPE='SCANL'` for **PBE0r**; include it for **PBE-SL0r**.
*   Start PBE-SL0r from a converged PBE or PBE0r restart (`START=F`) to avoid spurious unphysical cold-start states.
*   Using `TYPE='SCAN'` or `TYPE='R2SCAN'` with `TSCANDELOC=T` and `!NTBO` gives **SCAN0r** / **r²SCAN0r**.

### 5. Plane-Wave Hybrids (`PBE0`, `HSE06`, `SCAN0`, `r²SCAN0`)

Set `CDUAL=4.0` (exact pair-density FFT cutoff), start from a converged PBE restart (`START=F`), and keep `ACE=T` (default) for a ~19× speedup:

```text
!CONTROL
  !GENERIC NSTEP=100 DT=5.0 START=F !END
  !FOURIER EPWPSI=25. CDUAL=4.0 !END
  !DFT TYPE='PBE'
    !FOCK AEXX=0.25 HFSCREEN=0.2 ACE=T !END    ! omit HFSCREEN for PBE0
  !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T EDIFF=1.E-8 MIXTOL=1.E-10 !END
!END
!EOB
```

Plane-wave Fock works with k-points, `!KPOINTS SYMMETRY=T`, collinear/non-collinear spin, forces, stress, MPI k-groups, and CUDA GPU acceleration (do not combine `!FOCK` with `!NTBO` or `GAMMASUPER=T`).

### 6. Orbital-$\tau$ Meta-GGAs (`SCAN` & `r²SCAN`)

Enable orbital kinetic-energy density $\tau$ via `TSCANDELOC=T`:

```text
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T !END
  !FOURIER EPWPSI=25. CDUAL=2.0 !END
  !DFT TYPE='R2SCAN' TSCANDELOC=T !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T !END
!END
!EOB
```

Restarts written with `TSCANDELOC=T` store the $\tau$-potential $v_\tau(\mathbf{r})$ and must be read by runs that also specify `TSCANDELOC=T`. Both CPU OpenMP and the CUDA 5-buffer Davidson solver support `TSCANDELOC=T`.

### 7. Non-Collinear Spin & Spin–Orbit Coupling (`SOC`)

Enable two-component spinors (`NSPIN=3` inside `!STRUCTURE!OCCUPATIONS` in `.strc`) together with `SPINORBIT=T` in `!DFT`:

```text
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T !END
  !FOURIER EPWPSI=25. CDUAL=2.0 !END
  !DFT TYPE='PBE' SPINORBIT=T !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T !END
!END
!EOB
```

---

## How to Run C1 & C2 Convergence Certificates

1. **C1 (Descent Probe):** Copy your converged `.rstrt`, set `START=F` with `OPTIMIZER='DAV' MIXER='VARIATIONAL'`, and run. If the free energy drops by more than the noise slack ($\epsilon = 10^{-7}\text{ Ha}$), the previous state was not stationary.
2. **C2 (Frozen-Orbital Janak Test):** Evaluate four 1-step restarts (`START=F`, `!GENERIC NSTEP=1`, `!PSIDYN STOP=T`) while perturbing `!STRUCTURE!OCCUPATIONS CHARGE[E]=` by $q = \pm 0.01$ and $\pm 0.02$. Comparing the second-order finite difference $\partial\mathcal{A}/\partial f_n$ against the printed HOMO and LUMO eigenvalues $\epsilon_n$ exposes any missing derivative or potential term in $\tilde{H}$.

---

## Choosing an Optimizer & Troubleshooting

| Optimizer (`!PSIDYN`) | Recommended Use Case | Notes |
|---|---|---|
| `DAV` + `VARIATIONAL` | **Default** for bulk solids, hybrids, `SCAN`, `SOC`, and GPU runs | Reference iterative solver; full 5-buffer CUDA support. |
| `RMM` + `VARIATIONAL` | Large systems once warm-started | Automatically performs `RMMDELAY=8` Davidson steps first; take hybrid band gaps from `DAV`. |
| `CG` + `VARIATIONAL` | Band-by-band Rayleigh-quotient alternative | Reliable, typically slower than `DAV`/`RMM` for large band counts. |
| `EDFT` + `VARIATIONAL` | Difficult metallic/vacuum cases needing $\mu\text{eV}$ precision | Collinear spin only; slower than HM on large or AFM cells. |
| `MD` (Friction CP) | Reference checks & conditioning 200+ atom cold starts | For 216-atom bulk Si from random orbitals, run ~30 `MD` steps before restarting with HM. |
| `DAV` + `PULAY` | L-BFGS structural relaxation of molecules/slabs in vacuum | Eliminates the ~$10^{-5}\text{ Ha}$ HM density-tail noise floor; printed energies are not upper bounds. |
