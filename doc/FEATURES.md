# What VESPAW adds to CP-PAW

VESPAW is a development of CP-PAW (Peter E. Blöchl, Clausthal University
of Technology). The PAW engine, the input format and most of the physics
are those of CP-PAW; see `doc/manual.pdf` for them. This page lists what
VESPAW adds, each with a status:

- **Stable** — validated against independent references, in the
  regression suite, safe to use.
- **Experimental** — working and validated on the listed cases, but
  still changing or not yet broadly tested.
- **Prototype** — a research vehicle, not yet a finished feature.

All numbers below are reproduced by `python3 testsuite/run.py`
(case names in parentheses). Energies refer to scalar-relativistic
setups without ZORA, the default since 2026-09-29.

## Self-consistency

| Feature | Status | Description |
|---|---|---|
| Hamiltonian minimization (HM) — `MIXER='VARIATIONAL'` (**default**) | Stable | The Hamiltonian parameters (plane-wave potential, meta-GGA τ-potential, PAW one-center Hamiltonian) are the variables. The free energy is evaluated for the output state of every trial Hamiltonian, and a Kerker-preconditioned Anderson step is accepted only if it does not increase; the uniform-shift gauge mode is projected out. Works with `OPTIMIZER='DAV'`, `'RMM'` and `'CG'`. All three agree with Car–Parrinello friction dynamics within 1 µHa for Si, Al at 1000 K, AFM NiO (PBE, PBE+U, PBE0r, PBE-SL0r, TSCAN), MgO/PBE-SL0r and TSCAN Si (`si_pbe`, `al_hot`, `nio_*`, `mgo_pbesl0r`, `si_tscan`). `MIXTOL` is the mean-square potential residual [H²]. |
| Direct minimization (DM) — `OPTIMIZER='EDFT' MIXER='VARIATIONAL'` | Experimental | Direct minimization of the Mermin free energy over orbitals and an auxiliary occupation Hamiltonian (ensemble DFT), with a Kerker-preconditioned orbital direction and the same energy-monotone line search. Robust, but slower than HM for large or antiferromagnetic cells. Collinear spin only. Runs under MPI. |
| RMM-DIIS warm-up (`RMMDELAY`, default 8) | Stable | RMM-DIIS started from random orbitals converges to wrong states; the first `RMMDELAY` steps therefore use the Davidson solver. Set `RMMDELAY=0` for a warm restart. |
| Pulay / Anderson density mixing (`MIXER='PULAY'`, `'ANDERSON'`) | Stable | Conventional density mixing, kept for comparison. The energy printed is that of the mixed density and is not an upper bound. |

## Functionals and physics

| Feature | Status | Description |
|---|---|---|
| Exchange-correlation functionals | Stable | LDA (PZ, PW92), GGA (PBE, RPBE, PW91, revPBE, PBEsol, BLYP, BP86, …) and meta-GGA (SCAN, r²SCAN, SCAN-L), selected by number or name (`TYPE='PBEsol'`, also the VASP tags `PE`, `RP`, `91`, `RE`, `PS`). Checked pointwise against libxc to machine precision and against VASP (audit of October 2026). Full list: `!DFT TYPE` in the manual and Table 2.1 of the theory book. |
| Local hybrids PBE0r and PBE-SL0r | Stable | `!NTBO MODUS='HYBRID' HFWEIGHT=...` with `TYPE='PBE'` (PBE0r); add `DCTYPE='SCANL'` for PBE-SL0r (PBE everywhere, onsite exchange SCAN-L mixed with exact exchange; called SCAN0r before October 2026). The onsite Fock term is applied as an operator in all eigensolvers (`nio_pbe0r`, `nio_pbesl0r`, `mgo_pbesl0r`). |
| Local hybrids SCAN0r and r²SCAN0r | Experimental | `TYPE='SCAN'` or `'R2SCAN'` with `TSCANDELOC=T` and `!NTBO MODUS='HYBRID' HFWEIGHT=...`: orbital-τ meta-GGA everywhere plus onsite exact exchange. HM, RMM-DIIS and friction dynamics agree for NiO (`nio_scan0r_tscan`). |
| Plane-wave hybrids PBE0, HSE06, SCAN0, r²SCAN0 | Experimental | `!CONTROL!DFT!FOCK AEXX=0.25 !END` adds nonlocal Fock exchange for all orbitals (plane-wave pair densities with PAW compensation charges, one-center and frozen-core core–valence terms). `HFSCREEN=0.2` (1/Å, as VASP) gives HSE06 (PBE only); `TYPE='SCAN'`/`'R2SCAN'` with `TSCANDELOC=T` gives SCAN0/r²SCAN0. Adaptively compressed exchange (ACE, default), k-points with the BvK singularity correction, space-group symmetry, collinear and non-collinear spin, forces and stress, MPI over k-point groups. Gap shifts of Si, C, MgO and MnO agree with VASP 6.4.2 within 0.3–2 % (`si_hybrid`). Not with the onsite hybrids (`!NTBO`) or `GAMMASUPER=T`; B3LYP is not implemented. Use `CDUAL=4` (the default) for exact pair densities. |
| SCAN and r²SCAN meta-GGA (orbital τ) | Experimental | `TYPE='SCAN'` or `TYPE='R2SCAN'` with `TSCANDELOC=T`. Including the τ-potential in the variational SCF; spin-polarized correlation on the grid and in the one-center terms; setups built with PBE and the pseudized core τ in the plane-wave part. SCAN and r²SCAN band gaps of MgO agree with VASP within 0.06 eV (`si_tscan`, `si_r2scan`, `nio_tscan`). |
| DFT+U (Dudarev) | Stable | `!STRUCTURE!SPECIES!DFTU L= U[EV]= J[EV]= !END`. NiO, U−J = 6.3 eV: gap 3.12 eV; Davidson, RMM and friction MD agree (`nio_dftu`). |
| Γ-point half-sphere storage | Experimental | `!CONTROL!DFT GAMMASUPER=T`: at k=0 each real band is stored on half of the plane-wave sphere, and the iterative solvers work on these arrays (Si₆₄ at Γ 1.7 times faster than the pair-packed standard storage). Energies, forces, stress, spin polarization, the onsite hybrids, all eigensolvers, friction MD and MPI reproduce the standard storage; restart files are exchangeable (`si8_gammasuper`, `mgo_gammasuper`). Not with `!FOCK`; no effect for spinors and `TSCANDELOC=T`. |
| DFT-D3 and DFT-D4 dispersion corrections | Experimental | `!CONTROL!DFT!DISPERSION METHOD='D3BJ' !END` (or `'D3ZERO'`). Same conventions as VASP 6.4 `IVDW=12`/`11` (reference tables, cutoffs, no three-body term). The parameters follow the functional (PBE, RPBE, revPBE, PBEsol, SCAN, r²SCAN, PBE0, HSE06) or are given in the input. PBE0r and SCAN0r use the set of their base functional. On a 20-atom Ca–Mn–O test cell the dispersion energy equals VASP 6.4.2 to all five printed decimals when the same unit conversions are used. Energy, forces and stress, with forces exact to 1e-12 against finite differences (`si_d3`). `METHOD='D4'` (VASP `IVDW=13`) calls the dftd4 library through its C interface (build flag `-DCPPVAR_DFTD4`, link `-ldftd4`): EEQ charges, three-body term, energies, forces and stress identical to the dftd4 4.3.1 Python package to machine precision. |
| Spin–orbit coupling | Experimental | `!CONTROL!DFT SPINORBIT=T` with non-collinear spinors (`NSPIN=3`). Si: Γ-point splitting 48 meV (exp. 44 meV) (`si_soc`). |
| Dipole correction | Experimental | `!CONTROL!DFT DIPOLECORR=T` (Bengtsson), normal along the third lattice vector; the stress is not corrected (`h2o_dipole`). |
| Exact angular one-center XC | Experimental | `!CONTROL!DFT ANGULARXC='EXACT'` integrates the non-spherical one-center XC on an angular grid instead of the Taylor expansion (about 1.5× the cost per iteration). |
| Explicit partial-wave reference energies | Experimental | `!AUGMENT DEREF[H]=` for HBS setups (replaces the box-state energies). |

## Geometry optimization

| Feature | Status | Description |
|---|---|---|
| L-BFGS relaxation of atoms — `!RDYN OPTIMIZER='LBFGS'` | Experimental | Quasi-Newton optimization (limited-memory BFGS) as an alternative to damped dynamics. A step is taken only after the SCF has converged at the current geometry; the SCF tolerances are tightened automatically as the forces become small. Safeguards: backtracking when the energy rises, curvature and descent checks, adaptive trust radius (`MAXSTEP[AA]`). Converges on `FMAX[EV/AA]`. Needs `OPTIMIZER='DAV'`, `'RMM'` or `'CG'`; not yet with `!CONSTRAINTS`. Si: same structure and energy as friction dynamics, about 10× faster (`si_relax`); H2O: 7 geometries to 0.004 eV/Å. |
| Joint relaxation of atoms and cell | Experimental | `!CELL MOVE=T` with `!RDYN OPTIMIZER='LBFGS'` (or `!CELL OPTIMIZER='LBFGS'` alone at fixed fractional coordinates); `CONSTRAINTTYPE` `'FREE'`, `'NOSHEAR'`, `'ISOTROPIC'`; converges on `SMAX[GPA]`. Si: volume within 10⁻⁵ of Parrinello–Rahman friction dynamics (`si_relax`). |
| External pressure and stress | Experimental | `!CELL P[GPA]=` and the general tensor `STRESS[GPA]=` (also in Hartree/bohr³ as `P`, `STRESS`). The load acts on the actual cell: at equilibrium the printed stress equals P·1 + STRESS, for L-BFGS and for Parrinello–Rahman dynamics (`si_relax`). |
| ASE calculator and i-PI socket driver — `!RDYN OPTIMIZER='SOCKET'` | Experimental | `vespaw.calculator.Vespaw` drives one VESPAW run through a socket (i-PI protocol): every geometry from ASE (BFGS, FIRE, NEB, dimer, MD, phonopy) or i-PI continues the SCF from the previous wave functions. Energy, forces and virial are exchanged in the order of the input, the cell may change with `!CELL MOVE=T` (fixed plane-wave basis, as in VASP). On Si the socket energies at four geometries equal separate runs to 1e-11 H and the force equals the finite difference of the socket energies. |
| Molecular dynamics and nudged elastic band through ASE | Experimental | With the socket calculator, ASE integrators and NEB run on VESPAW energies and forces. NVE molecular dynamics of Si₈ at 1000 K (velocity Verlet, 1.5 fs, 60 steps) conserves the total energy to 0.22 meV/atom (drift 0.28 meV/atom/ps). Climbing-image NEB of the NH₃ umbrella inversion (5 images, FIRE) gives a barrier of 0.2610 eV, against 0.2611 eV for the separately relaxed planar saddle point. Forces need a tight SCF tolerance (`MIXTOL`). |

## Symmetry and parallelization

| Feature | Status | Description |
|---|---|---|
| Space-group symmetry | Stable | `!KPOINTS SYMMETRY=T`: irreducible k-points; density, one-center density matrices, forces and stress symmetrized. Agrees with the full mesh within 10⁻⁹ H including forces and stress (`symmetry_al`, `symmetry_si`). |
| MPI parallelization of the new solvers | Stable | k-point and plane-wave parallelization for HM, the DAV/RMM/CG solvers and symmetry. The full regression suite, including DM and the density mixers, gives the serial results on 4 MPI tasks (`VESPAW_REGRESSION_NP=4`). |
| Native Apple Silicon build | Stable | parameter file `parms.arm64`, about 2.2× faster than x86_64 under Rosetta. |
| GPU build (NVIDIA) | Experimental | nvfortran with OpenACC, cuFFT, cuBLAS and cuSOLVER (`parms.nvhpc_gpu`). Davidson, RMM-DIIS, density, forces and plane-wave Fock exchange run on the device. The physics is the same as in the CPU build, which stays bit-identical. Si₆₄ with HSE06 goes from about 3100 s to 12.3 s per SCF iteration on one V100S. Several GPUs work through k-point groups with one MPI rank per GPU. Splitting the plane waves of one k-point over GPUs is in progress. |

## Tooling

| Feature | Status | Description |
|---|---|---|
| `vespaw` command-line dispatcher | Stable | One command, dispatches by file extension; see [USAGE.md](USAGE.md). |
| YAML input frontend | Experimental | `vespaw run foo.yaml`; covers the common case, with a `raw:` passthrough for any `.cntl` keyword. |
| Python API (`python/`) | Experimental | Runs a deck and reads HDF5 results as numpy arrays. |
| `potentials` setup library | Experimental | One PAW setup file per element (105 elements). The lattice-constant benchmark is in progress; see [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for setups that are not yet validated. |
| Regression suite (`testsuite/`) | Stable | 22 cases checking energies, gaps, forces, stress and cross-optimizer agreement, in serial and MPI runs. |
| HDF5 results, schema 2 (`!CONTROL!HDF5OUT`) | Stable | `results.h5` has `schema_version` 2, and every atom-resolved dataset (positions, forces, atomic numbers, ASA charges, magnetic moments) is in input order. Internal species-sorted order is recorded through the `input_to_internal` and `internal_to_input` maps. It also has stress in eV/Å³ and a `converged` flag, so that a checkpoint written during the SCF is never taken as a converged result. The regression case `h5_order` runs NiO AFM with interleaved and with sorted input: equal energies, forces equal to the printed values within 5e-11 eV/Å, and moment signs on the right atoms. |
| Phonons with phonopy and phono3py (`vespaw.phonons`) | Experimental | `run_phonopy` and `run_phono3py` compute every displaced supercell through one socket run, subtract the residual force of the perfect supercell, and save `phonopy_params.yaml` or `phono3py_params.yaml`. For Si (2×2×2 supercell, u = 0.01 Å), phonopy gives a Γ optical frequency of 15.423 THz, against 15.424 THz from a direct frozen phonon. Nearest-neighbour fc3 elements agree with direct second differences within 4%. |
| Machine-learning dataset export (`vespaw export-ml`, `vespaw.mlexport`) | Experimental | Converts `results.h5` files, or the frames collected by the ASE calculator's `dataset=` option, to extended XYZ or DeePMD npy (energy, forces, stress or virial, magnetic moments). Each frame carries the code version, XC, cutoff, k mesh and a `theory_id` hash of the DFT, FOURIER, SPECIES and KPOINTS input. The export refuses to mix levels of theory and drops unconverged frames. |
| Automated search for electronic states (`vespaw explore`) | Experimental | Enumerates the collinear magnetic orders of the given species that are distinct under the space group (spglib), and adds orbital-occupation seeds for a d or f shell. Every seed is a temporary `!ORBPOT` bias in a first run, removed in a variational second run, then checked by a restart (C1 descent probe). With fixed occupations each order gets its own total spin. Seeds run in a local pool or as a Slurm array, and the report groups the endpoints into states up to symmetry. NiO (PBE+U, 2 Ni): AFM-II lowest, FM 162 meV/Ni higher, both insulating and certified. CoO (PBE+U, 26 seeds): the lowest AFM state (gap 1.65 eV) is reached by 2 orbital seeds, the spin-only seed stops 50 meV higher, and ten distinct insulating states are found. |

## Not yet available

Machine-learned initial guesses, and Born effective charges and the
dielectric constant (needed for polar phonons), are planned but not
implemented.
