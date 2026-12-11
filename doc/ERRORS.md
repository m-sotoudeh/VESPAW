# VESPAW error and warning codes

VESPAW reports problems in two places, both with a code, the location and
what to do.

* **Before a run** — `vespaw check FILE.cntl` (also run automatically by
  `vespaw FILE.cntl`): codes `INP-0nn`. Errors stop the run before the
  setups are built; `VESPAW_NOCHECK=1` skips the check.
* **During a run** — when the program stops, a framed block on standard
  error and in the `.prot` file names the code and the remedy. The exit
  status gives the category. A stop without catalog entry writes
  `ROOT.crash` (`ROOT.crash_<task>` under MPI) next to the `.prot` file;
  please attach it, with the `.cntl` and `.strc`, to an issue.

| Exit status | Category |
|---|---|
| 0 | normal end |
| 1 | the files could not be read (pre-flight check) |
| 2 | input (`INP`), restart file (`RST`), or a stop without catalog entry |
| 3 | PAW setup (`SET`) |
| 4 | convergence or numerics (`SCF`) |
| 5 | resources and files (`RES`) |

## Pre-flight check

| Code | Severity | Problem | What to do |
|---|---|---|---|
| `INP-001` | error | template placeholder left in the input | replace @NAME@ by a value (the deck was generated from a template and one substitution is missing) |
| `INP-002` | error | block not closed | add the missing !END (every !BLOCK needs one) |
| `INP-003` | error | !END without an open block | remove the extra !END or open the block it belongs to |
| `INP-004` | error | structure file not found | the run reads ROOT.strc next to ROOT.cntl; create it or pass --strc |
| `INP-010` | warning | unknown keyword | the input reader does not read this keyword, so it has no effect; check the spelling |
| `INP-011` | warning | unknown block | the input reader ignores this block (blocks are often renamed on purpose, e.g. !ORBPOT_OFF, to switch them off) |
| `INP-020` | error | plane-wave hybrid with onsite hybrid | !CONTROL!DFT!FOCK and !CONTROL!DFT!NTBO cannot be combined; use one of the two |
| `INP-021` | error | plane-wave hybrid with GAMMASUPER=T | remove GAMMASUPER=T; the standard Gamma-point storage works with hybrids |
| `INP-022` | error | HSE screening with a functional other than PBE | HFSCREEN (HSE06) is implemented for TYPE='PBE' only |
| `INP-023` | warning | CDUAL below 4 with a plane-wave hybrid | pair densities need CDUAL=4 (the default); smaller values truncate the exchange |
| `INP-024` | warning | plane-wave hybrid from a cold start | a hybrid iteration costs 100-200 semilocal iterations; converge PBE first and restart with START=F |
| `INP-030` | error | SCAN or r2SCAN without TSCANDELOC=T | add TSCANDELOC=T to !CONTROL!DFT (orbital-tau meta-GGA everywhere) |
| `INP-031` | error | Mermin occupations with SAFEORTHO=T | set SAFEORTHO=F in !CONTROL!PSIDYN; with SAFEORTHO=T the states are not eigenstates |
| `INP-032` | warning | GAMMASUPER=T has no effect here | half-sphere storage is used only at k=0 for scalar wave functions; it is ignored for spinors (NSPIN=3) and with TSCANDELOC=T |
| `INP-033` | warning | GAMMASUPER=T on a mesh without k=0 | half-sphere storage applies only to the Gamma point |

## Run-time stops

| Code | Stop in | Problem | What to do |
|---|---|---|---|
| `INP-101` | `READIN_MERMIN` | `!MERMIN` with `SAFEORTHO=T` | set `SAFEORTHO=F` in `!CONTROL!PSIDYN` |
| `INP-102` | `READIN_DFTTYPEFROMNAME` | functional name not recognized | check `TYPE` in `!CONTROL!DFT` (manual) |
| `INP-103` | `WAVES_FOCKCHECK` | `!FOCK` with `GAMMASUPER=T` | remove `GAMMASUPER=T` |
| `INP-104` | `STRCIN_OCCUP` | `SPIN[HBAR]` with `NSPIN=1` or `3` | use `NSPIN=2` for a spin moment |
| `INP-105` | `STRCIN_ATOM` | atom name does not start with a species name | species `'SI'`, atoms `'SI1'`, `'SI2'` |
| `INP-106` | `STRCIN_ATOM` | two atoms with the same name | rename |
| `INP-107` | `STRCIN_LATTICE` | `!LATTICE T=` missing | add the lattice vectors |
| `INP-108` | `STRCIN` | `LUNIT` and `LUNIT[AA]` both given | keep one |
| `INP-109` | `STRCIN_KPOINT` | invalid k-point mesh | `DIV=` with positive integers, or `R=` |
| `INP-110` | `READIN_FILES` | `!FILES!FILE` without `ID` or `NAME` | add both |
| `INP-111` | `DYNOCC_…` | too few bands for the electrons | increase `EMPTY` |
| `INP-112` | `STRCIN_SPECIES` | `NPRO` missing | add `NPRO=` |
| `INP-113` | `READIN_DFT` | invalid `ANGULARXC` | `'EXACT'` or `'TAYLOR'` |
| `INP-114` | `BUFFER$READ` | extra or missing `!END` in the `.cntl` or `.strc` file | `vespaw check FILE.cntl` shows the line |
| `INP-115` | `ATOMLIB$SCNTLLOOKUPONE` | unknown setup `TYPE` in `!SPECIES!AUGMENT` | `'NDLSS'`, `'HBS'` or `'KERKER'` |
| `RST-201` | `RESTART$CHECK` | restart file incomplete | `START=T`, or an earlier copy |
| `RST-202` | `READRESTART` | not a VESPAW restart file | check the file, or `START=T` |
| `RST-203` | `WAVES_READPSI` | k-point mesh changed | keep the mesh, or `START=T` |
| `RST-204` | `WAVES_READPSI` | `GAMMASUPER=T` with a non-Γ restart | `GAMMASUPER=F` or `START=T` |
| `RST-205` | `WAVES_READPSI` | spin treatment cannot be converted | `START=T` |
| `SET-301` | setup construction | negative-norm states (`OMAT NOT POSITIVE DEFINITE`) | another setup (`potentials/AUDIT.md`) or other radii |
| `SET-302` | `SETUP_…` | setup construction failed | check `!AUGMENT`, or a library setup |
| `SCF-401` | `LIB_LAPACK_…` | singular or NaN subspace matrix | restart with `SAFEORTHO=T`, smaller step or another optimizer; converge PBE first |
| `SCF-402` | `DYNOCC_MERMIN` | Fermi level not found | check charge, spin, `EMPTY` |
| `SCF-403` | `DYNOCC__PROPAGATE` | band energy far outside the physical range | far below the valence: ghost state, use another setup; diverging: smaller step or another optimizer |
| `SCF-404` | `PROTREPORT$GHOSTCHECK` | the final state has occupied bands spread far beyond the atomic valence levels (spread > largest atomic valence spread + 1.5 H): it collapsed into a ghost state of a setup, the energy is not physical; the .prot status reads COLLAPSED INTO A GHOST STATE | use the recommended setup (`potentials/RECOMMENDED.txt`) or another one (`potentials/AUDIT.md`) |
| `RES-501` | `FILEHANDLER…` | file could not be opened or closed | directory, permissions, disk space, concurrent runs |

The catalog is in `src/vespaw_error.f90` (`ERROR_LOOKUP`) and
`python/vespaw/check.py` (`CATALOG`); add new entries to both this file
and the code.
