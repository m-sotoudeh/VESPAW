# Using VESPAW

This page covers running a calculation from the command line and from
Python. The input reference (every block and keyword of `.cntl` and
`.strc`) is `doc/manual.pdf`; the methods are described in
`doc/theory.pdf`, and `doc/tutorial.pdf` works through examples.

## 1. The `vespaw` command

After the installation (see [INSTALL.md](INSTALL.md)), `vespaw` runs a
calculation and dispatches by file extension. Under `mpirun`, `mpiexec`
or `srun` it selects the parallel build.

```
usage: vespaw [--np] FILE.<cntl|dcntl|dpcntl|bcntl|pcntl|gcntl> [args...]
       vespaw run FILE.yaml [args...]   (or just: vespaw FILE.yaml)
       vespaw check FILE.cntl [--strc FILE.strc]
```

| Extension | Runs |
|---|---|
| `.cntl` | the SCF/MD driver (the main calculation) |
| `.dcntl` | density-of-states post-processing |
| `.dpcntl` | DOS plotting |
| `.bcntl` | band structure |
| `.pcntl` | pre-optimizer |
| `.gcntl` | "grab" post-processor |
| `.yaml`/`.yml`, or `vespaw run ...` | the YAML input frontend (§4) |
| `vespaw check FILE.cntl` | pre-flight input check (below) |
| `vespaw convert ...` | structure-file importer (§2) |
| `vespaw doctor` | check the installation |
| `vespaw export-ml ...` | training data for machine-learned potentials (§5) |
| `vespaw explore ...` | search for magnetic and orbital states (§5) |

```sh
vespaw foo.cntl                                                      # serial
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpirun -np 4 vespaw foo.cntl # MPI
```

The other CP-PAW tools (`strc`, `tostrc`, `toxyz`, `tra`, `wave`,
`murnaghan`, …) are called by their executable names
`vespaw_<name>.x` in `bin/<arch>/`.

### Pre-flight input check

`vespaw check FILE.cntl` reads the deck and its `.strc` and reports, each
with a code, the file and line, and what to do:

* errors: leftover template placeholders (`@NAME@`), unbalanced
  `!BLOCK … !END`, a missing structure file, and option combinations the
  code refuses (`!FOCK` with `!NTBO` or `GAMMASUPER=T`, `HFSCREEN` with a
  functional other than PBE, `TYPE='SCAN'` without `TSCANDELOC=T`,
  `!MERMIN` with `SAFEORTHO=T`);
* warnings: keywords and blocks the input reader does not know (with a
  "did you mean" suggestion), and options that do not do what one may
  expect (a hybrid from a cold start, `CDUAL<4` with a hybrid,
  `GAMMASUPER=T` where it has no effect).

The same check runs before every `vespaw FILE.cntl`: errors stop the run
before the setups are built, warnings are printed and the run goes on.
`VESPAW_NOCHECK=1` skips it. Blocks renamed on purpose to switch them off
(`!ORBPOT_OFF`) are not reported. The list of known keywords is extracted
from the Fortran input reader (`python3 -m vespaw._extract_keys`).

## 2. Building a structure file

`.strc` files can be written by hand (see `doc/manual.pdf` and the
annotated template `examples/installation/template_full.cntl`) or
generated from any structure file that ASE can read (CIF, POSCAR, …)
plus species definitions from the [setup library](../potentials/README.md):

```sh
vespaw convert POSCAR mgo.strc \
    --species-from potentials/mg_ndlss_v0.strc-species potentials/o_ndlss_v0.strc-species \
    --kdiv 4 4 4 --empty 4
```

## 3. A minimal calculation

The decks in `examples/tutorial/` and `testsuite/` are complete, checked
inputs and the best starting point. A minimal control file for a PBE
calculation with the default variational SCF:

```
!CONTROL
  !GENERIC NSTEP=300 DT=5.0 START=T !END
  !FOURIER EPWPSI=25. CDUAL=2.0 !END
  !DFT TYPE='PBE' !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T !END
!END
!EOB
```

```sh
vespaw foo.cntl
```

Output files:

- `foo.prot`: the report (input echo, system, model, SCF history,
  energies, k-points and occupations, charges and moments, forces,
  stress, timing) in eV, Å and GPa;
- `foo.log`: the full protocol of the run;
- `foo.rstrt`: the restart file (`START=F` continues from it).

`!HDF5OUT READ=T FILE='results.h5' !END` in `!CONTROL` writes the results
also to an HDF5 file, which the Python API reads (§5).

### Certified convergence (C1 descent probe)

When the SCF stops at a fixed geometry (optimizers `DAV`, `RMM` and `CG`),
VESPAW restarts the mixer from the converged orbitals, as a new run from
the restart file would, and converges again. A local minimum does not
lose energy on the way back. If the energy drops by more than
`C1TOL[EV]` (default 0.5 meV) the first stop was premature: the run
continues from the lower state and probes again, at most `C1MAXPROBE`
times (default 3). The probe usually costs 2 to 6 iterations.

```
!PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=T STOP=T
        CERTIFY=T C1TOL[EV]=0.0005 C1MAXPROBE=3 !END
```

The verdict is in the status section and the summary of the `.prot` file
(`Certification (C1): PASS, 1 probe(s), E(final)-E(first stop) ...`) and in
`results.h5` (`/results/c1_verdict`, `c1_energy_change`, `c1_probes`,
`c1_tol`), read by Python as `Result.c1_verdict`:

- `PASS`: the returned state did not lose energy in its last probe. With
  more than one probe, the earlier stops were premature and the energy
  change shows by how much.
- `FAIL`: it still dropped after `C1MAXPROBE` probes.
- `UNFINISHED`: `NSTEP` or a stop signal ended the run during a probe.
- `OFF` (`CERTIFY=F`) and `NOT RUN` (friction dynamics, EDFT, socket and
  L-BFGS runs, which stop through their own criteria).

With `MIXER='VARIATIONAL'` the probe is exactly the restart test of the
certification paper: the first Hamiltonian is the one of the returned
orbitals. Density mixers (Pulay, Anderson) only forget their history.

### Partial HM for large cells

In large cells the line search of the variational mixer rejects more
trial steps far from the solution (37% in an 80-atom oxide, 3 to 5% in
small cells). `PREMIXER` lets a density mixer do the first part of the
SCF: it runs until its density residual falls below `PRETOL`, and then
`MIXER='VARIATIONAL'` takes over for the final approach, so the C1 probe
and the variational stop still apply.

```
!PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' PREMIXER='PULAY' PRETOL=1.E-4
        SAFEORTHO=T STOP=T !END
```

`PREMIXER` takes `'PULAY'` or `'ANDERSON'`. The default is no pre-phase.

## 4. YAML input

For a standard plane-wave calculation (functional, cutoff, k-points,
SCF settings), a short YAML file is converted to `.cntl` and `.strc`:

```yaml
vespaw:
  schema: 1

system:
  structure: POSCAR

electronic:
  xc:
    functional: PBE          # any TYPE name, PBE0 / HSE06 / SCAN0 / R2SCAN0, or PBE0R / PBE-SL0R / SCAN0R
  basis:
    wavefunction_cutoff: 25 Ry
  kpoints:
    mesh: [4, 4, 4]

scf:
  max_iterations: 100
  diagonalizer:
    method: davidson          # davidson | rmm-diis | cg

ions:
  mode: static                # or relax
```

```sh
vespaw run foo.yaml
```

Any `.cntl` keyword without a YAML field is reached through a `raw:`
section, which mirrors the `.cntl` block tree:

```yaml
raw:
  FOURIER:
    CDUAL: 2.5
  MERMIN:
    READ: false
```

The schema is documented in the docstring of
`python/vespaw/yaml_input.py`; unknown keys are rejected with a message
naming them. Runnable examples: `testsuite/yaml_frontend/`,
`testsuite/yaml_raw/`.

## 5. Python

```sh
pip install -e python/
```

```python
from vespaw import Calculation

calc = Calculation("foo.cntl", env={"OPENBLAS_NUM_THREADS": "1"})
result = calc.run()

result.energy           # eV
result.forces           # (nat, 3) ndarray, eV/Å, in input atom order
result.stress           # (3, 3) ndarray, eV/Å³ (None unless computed)
result.magnetic_moments # per atom, Bohr magneton (spin-polarized runs)
result.gap              # LUMO - HOMO in eV (None without eigenvalue data; see result.is_metal)
result.provenance["git_revision"]
atoms = result.to_atoms()   # ase.Atoms with energy, forces, stress, magmoms
```

The deck must contain `!HDF5OUT READ=T FILE='results.h5' !END`; the API
reads the results back and does not modify the input. `Calculation.run()`
also writes a provenance record `run.json` next to the results file. For
YAML input, `vespaw.yaml_input.prepare_run(yaml_path)` validates and
converts the input and returns a ready-to-run `Calculation`. The full API
is described in the docstring of `python/vespaw/__init__.py`.

Atom order: VESPAW sorts the atoms by species internally, but every
atom-resolved array of `results.h5` (positions, forces, moments, charges,
atomic numbers) is written in the order of the structure input (schema
version 2, since 2026-12-11). The file also holds the 0-based maps
`input_to_internal` and `internal_to_input`. Files without a
`schema_version` attribute are older and list the atoms in internal order:
`Result.from_file` warns when it reads one, and the ML export refuses it.
The file is rewritten at every print step: `result.converged` is `True`
only for the final state of a run that stopped because it converged
(`result.stop_reason` says why it stopped). The ML export drops the
others.

### ASE calculator (driven through a socket)

`vespaw.calculator.Vespaw` is an [ASE](https://wiki.fysik.dtu.dk/ase/)
calculator. It writes the input with the YAML frontend, starts VESPAW once
with `!RDYN OPTIMIZER='SOCKET'`, and then sends every new geometry through
a socket (i-PI protocol). VESPAW continues the SCF from the wave functions
of the previous geometry, so a relaxation, NEB or molecular-dynamics run
does not restart from scratch at every step.

At every new geometry the variational mixer does not start from the
Hamiltonian of the last geometry but from one extrapolated to second order
from the three previous geometries, with the coefficients fitted to the
atomic displacements (`!PSIDYN EXTRAPOLATE=T`, the default). In NVE
dynamics of Si₈ this halves the SCF iterations per step (7.3 instead of
13.8) and the wall time, with the same energy conservation.
`EXTRAPOLATE=F` turns it off.

```python
from ase.build import bulk
from ase.optimize import BFGS
from vespaw.calculator import Vespaw

atoms = bulk("MgO", "rocksalt", a=4.21, cubic=True)
with Vespaw(xc="PBE", cutoff=40, kpts=(4, 4, 4), directory="mgo",
            dispersion="D3BJ") as calc:
    atoms.calc = calc
    print(atoms.get_potential_energy())    # eV
    BFGS(atoms).run(fmax=0.02)
```

Options: `xc`, `hybrid_weight`, `cutoff` (Ry), `kpts`, `kshift`,
`diagonalizer`, `mixer`, `ediff` (eV, default 1e-7), `mixtol` (density residual, default 1e-10), `dispersion` (`'D3BJ'`, `'D3ZERO'`,
`'D4'`), `stress`, `max_scf`, `nprocs` (MPI tasks), `command`, and `raw`
for any other `.cntl` keyword (same nesting as the YAML `raw:` section).
`calc.results['converged']` is `False`, with a warning, when the SCF did
not converge within `max_scf` iterations at a geometry. Forces and
positions are exchanged in the order of the `Atoms` object. Spin-polarized
runs also return `calc.results['magmoms']` (spin moment in each atomic
sphere). With `dataset='frames.extxyz'` every evaluated geometry is
appended to that file with its labels and settings, for the ML export
below.

The plane-wave basis stays fixed while the cell changes (cell relaxation
with an ASE filter, NPT dynamics), as in VASP. Start a new calculator
after large changes of the cell. A different number or kind of atoms
starts a new VESPAW run automatically.

Any other program that speaks the i-PI protocol (i-PI itself for
path-integral dynamics, PLUMED through i-PI) can drive VESPAW in the same
way: write a deck with `!RDYN OPTIMIZER='SOCKET' UNIX='name' !END` (or
`HOST=`/`PORT=`) and start it as usual.

### Phonons with phonopy and phono3py

`vespaw.phonons` runs the finite-displacement workflows of
[phonopy](https://phonopy.github.io/phonopy/) (harmonic force constants)
and [phono3py](https://phonopy.github.io/phono3py/) (third-order force
constants, lattice thermal conductivity) with forces from the ASE
calculator. All displaced supercells of one size share one VESPAW run.
The forces of the undisplaced supercell are subtracted. The results are
phonopy's own files, so everything after the forces (band structure,
DOS, thermal properties, conductivity) is done with phonopy and phono3py
themselves.

```python
import numpy as np
from ase.build import bulk
from vespaw.calculator import Vespaw
from vespaw.phonons import run_phonopy, run_phono3py, supercell_kpts

si = bulk("Si", "diamond", a=5.469)
sc = 2 * np.eye(3, dtype=int)
with Vespaw(xc="PBE", cutoff=30, kpts=supercell_kpts((8, 8, 8), sc),
            stress=False, directory="si_ph") as calc:
    ph = run_phonopy(si, calc, sc)                     # phonopy_params.yaml
    ph3 = run_phono3py(si, calc, sc, cutoff_pair_distance=4.0)

ph.run_mesh([20, 20, 20]); ph.run_thermal_properties()
ph3.mesh_numbers = [11, 11, 11]
ph3.init_phph_interaction(); ph3.run_thermal_conductivity(temperatures=[300])
```

Choose the k-point mesh for the supercell (`supercell_kpts` keeps the
density of a unit-cell mesh) and keep the SCF tight (the calculator
defaults are meant for forces). Polar materials need the Born charges
and the dielectric constant for the non-analytic (LO–TO) correction:
`run_phonopy(..., born=Z, epsilon=eps)` with the results of the next
section.

Install with `pip install phonopy phono3py`.

### Polarization, Born charges and optical spectra

`!CONTROL!HDF5OUT READ=T FILE='results.h5' WAVES=T !END` adds the
eigenstates, their PAW projections and the one-center matrices
<φ|e^{-iq·r}|φ> − <φ̃|e^{-iq·r}|φ̃> to `results.h5` (serial runs with fixed
occupations and collinear spin, no `SYMMETRY=T`). From these,
`vespaw.berry` computes the Berry-phase polarization and
`vespaw.optics` the independent-particle dielectric function.

```python
from ase.build import bulk
from vespaw import berry, optics
from vespaw.phonons import run_phonopy

mgo = bulk("MgO", "rocksalt", a=4.2565)
born = berry.born_charges(mgo, directory="mgo_born", displacement=0.01,
                          xc="PBE", cutoff=30, kpts=(4, 4, 4))
print(born["Z_asr"], born["asr_error"])     # Z* in units of e, (nat, 3, 3)

p = berry.polarization("run/results.h5")    # P in e/bohr^2 and C/m^2
eps = optics.dielectric("dense_run/results.h5", broadening=0.1)
print(eps["eps_inf"])                       # clamped-ion eps_inf, (3, 3)
optics.write_spectrum(eps, "eps.dat")       # omega, eps1, eps2, alpha
```

- **Born charges.** `born_charges` displaces each atom by ±`displacement`
  (Å) along x, y and z and restarts every run from the orbitals of the
  undisplaced crystal. `Z_asr` has the acoustic sum rule imposed. The
  polarization itself is defined modulo a quantum, only differences are
  physical, and the finite differences remove the quantum.
- **Optical spectra.** The dipole matrix elements come from the PAW
  momentum (plane-wave part plus one-center terms). Use a dense k mesh
  and empty bands (`!OCCUPATIONS EMPTY=`) for the energy range of
  interest. Si on a 10×10×10 mesh: ε∞ = 13.90, VASP LOPTICS 13.87. There are no local-field and no excitonic effects,
  so `eps_inf` is typically 5 to 10 % above a calculation with local
  fields (a finite-field route is planned).

### Searching for electronic states

In magnetic transition-metal and f-electron compounds an SCF run can
converge to a metastable magnetic or orbital state, sometimes several
tenths of an eV above the ground state. `vespaw explore` (module
`vespaw.explore`) runs one deck from many seeds and sorts the endpoints
into distinct states:

```sh
vespaw explore setup coo.cntl --magnetic CO --electrons CO=7 -o coo_states
vespaw explore run coo_states --jobs 4 --threads 2      # local, 4 runs at a time
vespaw explore report coo_states                        # report.md, report.json
```

- **Seeds.** Every collinear arrangement of moments on the magnetic atoms
  of the cell, with arrangements related by a space-group operation or a
  global spin flip counted once. With `--electrons` (d count per species,
  or `U=f2` for f electrons) each arrangement also gets orbital seeds:
  in the partly filled spin channel the chosen orbitals are attracted and
  the others repelled, the same choice on all sites and a few random
  per-site choices. `--orbitals DXY DYZ DXZ` restricts the choice and
  `--max-seeds` caps the number of seeds.
- **Total spin.** Without `!MERMIN` (or with `FIXS=T`) VESPAW keeps the
  total spin at `SPIN[HBAR]`, so each arrangement gets its own value from
  the nominal high-spin moments (from `--electrons`, or `--moments NI=2`).
  With a free spin the deck is left as it is.
- **Runs.** Each seed runs in two stages: damped wave-function dynamics
  with the seed as an orbital potential (`!STRUCTURE!ORBPOT`), then a
  restart without the potential, converged with Davidson and the
  variational mixer. A third run restarts the endpoint once more (descent
  probe C1): an energy drop larger than `--c1-tol` (default 0.5 meV) means
  the endpoint was not a local minimum.
- **Report.** Endpoints with the same energy (within 1 meV) and the same
  moments (within 0.1 μB, up to symmetry and a global flip) form one state.
  The states are listed from the lowest energy up, with their gap, the
  moments, the seeds that reached them and the C1 result. A seed whose
  C1 restart went further down is grouped by the restart endpoint, and a
  state counts as certified when at least one of its endpoints passed.

The cell is taken as given: orders that need a larger cell need a
supercell deck. On a Slurm cluster `vespaw explore slurm DIR --submit
--sbatch '--time=24:00:00' --preamble modules.sh` submits one array task per
seed, `--command 'mpirun -np 4 vespaw {cntl}'` runs each seed with MPI.
The lowest state found is the lowest of the states the seeds reached,
not a proven ground state.

### Training data for machine-learned potentials

`vespaw.mlexport` (command line `vespaw export-ml`) collects labelled
frames from `results.h5` files and from `Vespaw(dataset=...)` files and
writes extended XYZ (read by MACE, NequIP, Allegro, GAP) or DeePMD-kit
npy systems:

```sh
vespaw export-ml -o train.extxyz md/frames.extxyz runs/
vespaw export-ml -f deepmd -o deepmd_data runs/
```

Every frame carries a `theory_id`, a hash of the input that fixes the
level of theory (functional, Fock exchange, dispersion, setups, onsite
hybrid, DFT+U, cutoff, k mesh). Frames of different `theory_id` are not
written into one data set unless `--allow-mixed` is given, and frames
whose SCF did not converge are dropped unless `--all` is given.

## 6. Regression suite

```sh
python3 testsuite/run.py            # all cases
python3 testsuite/run.py pbe_atom   # one case
python3 testsuite/run.py si_pbe:dav_var   # one run of a case
VESPAW_REGRESSION_NP=4 python3 testsuite/run.py   # with 4 MPI tasks
VESPAW_REGRESSION_OPTIONAL=1 python3 testsuite/run.py   # include the long optional runs
```

Each case solves one system with several optimizers and checks energies,
gaps, forces and stresses against stored references and against each
other; see the docstring of `testsuite/run.py`.
