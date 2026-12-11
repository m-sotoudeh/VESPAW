"""ASE calculator for VESPAW.

VESPAW is started once and then driven through a socket (i-PI protocol,
``!RDYN OPTIMIZER='SOCKET'``): ASE sends every new geometry, VESPAW
converges the SCF starting from the wave functions of the previous
geometry and sends back the energy, forces and stress. Everything in ASE
that needs energies and forces works on top of it: optimizers (BFGS,
FIRE), NEB and the dimer method, molecular dynamics, phonopy, i-PI and
PLUMED.

Example
-------
>>> from ase.build import bulk
>>> from ase.optimize import BFGS
>>> from vespaw.calculator import Vespaw
>>> atoms = bulk("Si", "diamond", a=5.43)
>>> with Vespaw(xc="PBE", cutoff=30, kpts=(4, 4, 4), directory="si") as calc:
...     atoms.calc = calc
...     print(atoms.get_potential_energy())          # eV
...     BFGS(atoms).run(fmax=0.01)

Units are those of ASE (eV, Angstrom). The input deck is written with the
YAML front end of VESPAW (vespaw.yaml_input), so the same functionals,
setups (potentials/RECOMMENDED.txt) and defaults apply. Any .cntl keyword
can be added through ``raw``, a nested dict that mirrors the !CONTROL
block tree, for example ``raw={"PSIDYN": {"RMMDELAY": 3}}``.

The plane-wave basis is kept fixed while the cell changes (as in VASP):
in a cell relaxation or an NPT run the energy refers to the basis of the
first cell. Restart the calculator after large changes of the cell.
"""
from __future__ import annotations

import json
import os
import shlex
import warnings
import subprocess
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.socketio import SocketIOCalculator

from . import yaml_input

__all__ = ["Vespaw"]

_RUN_NAME = "vespaw"


def _merge(a: Dict[str, Any], b: Dict[str, Any]) -> Dict[str, Any]:
    """Nested merge of two raw-block dicts, b wins."""
    out = dict(a)
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


class Vespaw(Calculator):
    """VESPAW as an ASE calculator, driven through a socket.

    Parameters
    ----------
    xc : functional (PBE, PBEsol, RPBE, SCAN, R2SCAN, PBE0r, SCAN0r, PBE0,
        HSE06, ...), as in the YAML input.
    hybrid_weight : exact-exchange fraction of the onsite or plane-wave
        hybrids (required for PBE0r/SCAN0r, default 0.25 for PBE0/HSE06).
    cutoff : wave-function cutoff in Ry.
    kpts : Monkhorst-Pack divisions; kshift: their shift (0 or 1 each).
    diagonalizer : 'davidson' (default), 'rmm-diis' or 'cg'.
    mixer : 'variational' (default), 'pulay', ...
    ediff : SCF energy tolerance in eV (default 1e-7).
    mixtol : tolerance of the density residual (default 1e-10). Forces need
        a converged density: with the energy test alone the variational
        mixer can stop with force errors of 0.02 eV/Angstrom.
    dispersion : None, 'D3BJ', 'D3ZERO' or 'D4' (D4 needs a build with the
        dftd4 library).
    stress : compute the stress and let ASE change the cell (default True).
    raw : extra .cntl blocks and keywords, merged last.
    directory : working directory of the run (created if needed).
    command : how to start VESPAW; '{cntl}' is replaced by the input file.
        Default: 'vespaw {cntl}', or with nprocs > 1
        '$VESPAW_MPIRUN -np N vespaw {cntl}'.
    nprocs : number of MPI tasks for the default command.
    max_scf : largest number of SCF iterations per geometry. A result that
        is not converged by then is returned with a warning, and
        ``calc.results['converged']`` is False.
    timeout : seconds to wait for VESPAW to connect.
    dataset : path of an extended-XYZ file. Every evaluated geometry is
        appended with its energy, forces, stress, spin moments, SCF status
        and the settings of the run, ready for vespaw.mlexport and for
        training machine-learned potentials. Frames whose SCF did not
        converge are kept but marked ``converged=False``.

    Spin-polarized runs also return ``magmoms``: the spin moment in the
    atomic sphere of each atom (Bohr magneton, input order).
    """

    implemented_properties = ["energy", "free_energy", "forces", "stress",
                              "magmoms"]
    _socket_properties = ("energy", "free_energy", "forces", "stress")

    def __init__(self, *, xc: str = "PBE", hybrid_weight: Optional[float] = None,
                 cutoff: float = 30.0, kpts: Sequence[int] = (1, 1, 1),
                 kshift: Sequence[int] = (0, 0, 0),
                 diagonalizer: str = "davidson", mixer: str = "variational",
                 ediff: float = 1.0e-7, mixtol: float = 1.0e-10,
                 dispersion: Optional[str] = None,
                 stress: bool = True, raw: Optional[Dict[str, Any]] = None,
                 directory: str = ".", command: Optional[str] = None,
                 nprocs: int = 1, max_scf: int = 200,
                 timeout: float = 3600.0, log=None,
                 dataset: Optional[str] = None):
        super().__init__(directory=directory)
        self.parameters.update(
            xc=xc, hybrid_weight=hybrid_weight, cutoff=cutoff,
            kpts=tuple(kpts), kshift=tuple(kshift), diagonalizer=diagonalizer,
            mixer=mixer, ediff=ediff, mixtol=mixtol, dispersion=dispersion,
            stress=stress,
            raw=raw or {}, max_scf=int(max_scf))
        self.command = command
        self.nprocs = nprocs
        self.timeout = timeout
        self.log = log
        self.dataset = dataset
        self._socketcalc: Optional[SocketIOCalculator] = None
        self._numbers = None
        self._proc: Optional[subprocess.Popen] = None
        self.socketname = f"vespaw{os.getpid()}x{id(self) % 100000}"

    # ------------------------------------------------------------------
    def write_input(self, atoms) -> Path:
        """Writes vespaw.cntl and vespaw.strc for `atoms` into the
        directory and returns the path of the .cntl file."""
        import ase.io
        p = self.parameters
        wd = Path(self.directory)
        wd.mkdir(parents=True, exist_ok=True)
        poscar = wd / f"{_RUN_NAME}.vasp"
        ase.io.write(poscar, atoms, format="vasp", direct=False, sort=False)

        socket_raw: Dict[str, Any] = {
            "GENERIC": {"FORCES": True, "STRESS": bool(p["stress"])},
            "RDYN": {"OPTIMIZER": "SOCKET",
                     "UNIX": self.socketname, "TIMEOUT[S]": float(self.timeout),
                     "NSCFMAX": p["max_scf"]},
        }
        if p["stress"]:
            socket_raw["CELL"] = {"MOVE": True}
        if p["dispersion"]:
            socket_raw["DFT"] = {"DISPERSION": {"METHOD": str(p["dispersion"]).upper()}}
        cfg = {
            "vespaw": {"schema": 1},
            "system": {"structure": poscar.name},
            "electronic": {
                "xc": {"functional": p["xc"]},
                "basis": {"wavefunction_cutoff": f"{p['cutoff']} Ry"},
                "kpoints": {"mesh": list(p["kpts"]), "shift": list(p["kshift"])},
            },
            "scf": {"max_iterations": 100000000,
                    "convergence": {"energy": f"{p['ediff']} eV",
                                    "density": float(p["mixtol"])},
                    "diagonalizer": {"method": p["diagonalizer"]},
                    "mixing": {"method": p["mixer"]}},
            "raw": _merge(socket_raw, p["raw"]),
        }
        if p["hybrid_weight"] is not None:
            cfg["electronic"]["xc"]["hybrid"] = {"weight": p["hybrid_weight"]}
        lowered = yaml_input.validate_and_lower(cfg, wd)
        cntl = wd / f"{_RUN_NAME}.cntl"
        cntl.write_text(lowered.cntl_text)
        yaml_input._run_convert(lowered.structure_path, wd / f"{_RUN_NAME}.strc",
                                lowered.kdiv, lowered.kshift)
        return cntl

    def _launch(self, atoms, properties, port, unixsocket):
        cntl = self.write_input(atoms)
        if self.command is not None:
            argv = shlex.split(self.command.format(cntl=cntl.name))
        elif self.nprocs > 1:
            mpirun = os.environ.get("VESPAW_MPIRUN", "mpirun")
            argv = [mpirun, "-np", str(self.nprocs), "vespaw", cntl.name]
        else:
            argv = ["vespaw", cntl.name]
        out = open(Path(self.directory) / f"{_RUN_NAME}.out", "w")
        self._proc = subprocess.Popen(argv, cwd=self.directory,
                                      stdout=out, stderr=subprocess.STDOUT)
        return self._proc

    # ------------------------------------------------------------------
    def calculate(self, atoms=None, properties=("energy",),
                  system_changes=all_changes):
        Calculator.calculate(self, atoms, properties, system_changes)
        # a new run for other atoms (count or species), the same run for
        # new positions and cells
        if self._socketcalc is not None and (
                self._numbers is None
                or len(self._numbers) != len(self.atoms)
                or (self._numbers != self.atoms.numbers).any()
                or "pbc" in system_changes):
            self.close()
        if self._socketcalc is None:
            self._numbers = self.atoms.numbers.copy()
            self._socketcalc = SocketIOCalculator(
                unixsocket=self.socketname, launch_client=self._launch,
                log=self.log)
        props = [q for q in properties if q in self._socket_properties]
        if "stress" in props and not self.parameters["stress"]:
            raise ValueError("stress requested, but Vespaw(stress=False)")
        if not props:
            props = ["energy"]
        # numbers and pbc are fixed within one run (checked above)
        self._socketcalc.calculate(self.atoms.copy(), props,
                                   ["positions", "cell"])
        self.results = dict(self._socketcalc.results)
        info = self.results.pop("morebytes", None)
        if info is not None:
            try:
                info = json.loads(bytes(np.asarray(info, dtype=np.uint8)).decode())
            except ValueError:
                info = {}
            self.results["converged"] = bool(info.get("converged", True))
            self.results["nscf"] = info.get("nscf")
            if "magmoms" in info:
                self.results["magmoms"] = np.asarray(info["magmoms"], dtype=float)
            if not self.results["converged"]:
                warnings.warn(f"VESPAW: SCF not converged after {info.get('nscf')}"
                              " iterations (max_scf); energy and forces are "
                              "from the last iteration", RuntimeWarning)

        if self.dataset is not None:
            self._append_frame()

    def settings(self) -> Dict[str, Any]:
        """The settings that define the level of theory of the labels."""
        p = self.parameters
        out = {"code": "VESPAW", "xc": p["xc"], "cutoff_ry": float(p["cutoff"]),
               "kpts": " ".join(str(k) for k in p["kpts"]),
               "kshift": " ".join(str(k) for k in p["kshift"]),
               "dispersion": p["dispersion"] or "none"}
        if p["hybrid_weight"] is not None:
            out["hybrid_weight"] = float(p["hybrid_weight"])
        wd = Path(self.directory)
        cntl, strc = wd / f"{_RUN_NAME}.cntl", wd / f"{_RUN_NAME}.strc"
        if cntl.exists() and strc.exists():
            from .mlexport import theory_id
            out["theory_id"] = theory_id(cntl.read_text(), strc.read_text())
        return out

    def _append_frame(self):
        import ase.io
        from ase.calculators.singlepoint import SinglePointCalculator
        frame = self.atoms.copy()
        props = {k: self.results[k] for k in
                 ("energy", "free_energy", "forces", "stress", "magmoms")
                 if k in self.results}
        frame.calc = SinglePointCalculator(frame, **props)
        frame.info.update(self.settings())
        frame.info["converged"] = bool(self.results.get("converged", True))
        if self.results.get("nscf") is not None:
            frame.info["nscf"] = int(self.results["nscf"])
        ase.io.write(Path(self.dataset), frame, format="extxyz", append=True)

    def close(self):
        """Ends the VESPAW run (sends EXIT) and closes the socket."""
        if self._socketcalc is not None:
            self._socketcalc.close()
            self._socketcalc = None
        if self._proc is not None:
            try:
                self._proc.wait(timeout=60)
            except subprocess.TimeoutExpired:
                self._proc.kill()
            self._proc = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass
