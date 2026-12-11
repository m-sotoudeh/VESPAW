"""Training data for machine-learned interatomic potentials from VESPAW.

Collects labelled structures (energy, forces, stress, spin moments) and
writes them in the formats the common MLIP codes read:

* ``extxyz``: extended XYZ as written by ASE, read by MACE, NequIP,
  Allegro, GAP and most others. Energies in eV, forces in eV/Angstrom,
  stress in eV/Angstrom^3 (ASE convention), plus ``virial`` (eV) in the
  frame info.
* ``deepmd``: the DeePMD-kit npy layout, one system directory per
  composition with ``type.raw``, ``type_map.raw`` and ``set.000/`` holding
  ``box``, ``coord``, ``energy``, ``force`` and ``virial``.

Sources are
* ``results.h5`` files (``!CONTROL!HDF5OUT``, schema 2 or later: atoms in
  input order). Files of schema 1 are refused, their atoms are in the
  internal species-sorted order.
* extended-XYZ files written by the ASE calculator with
  ``Vespaw(dataset=...)``: one frame per evaluated geometry of a
  relaxation, an MD run, NEB, phonon displacements, ...
* directories, searched recursively for both.

Every frame carries a ``theory_id``: a hash of everything in the input
that fixes the level of theory of its labels (the !DFT block with
functional, Fock exchange and dispersion, every !SPECIES block with its
setup, onsite hybrid and DFT+U, the plane-wave cutoff and the k-point
mesh). The functional, cutoff and k-points are also stored readably.
Frames of different theory_id are not mixed into one data set unless
``allow_mixed=True``: labels of different functionals, setups or cutoffs
are inconsistent training targets.
Frames whose SCF did not converge are dropped unless ``converged_only``
is False.

Example
-------
>>> from vespaw import mlexport
>>> frames = mlexport.collect(["md/frames.extxyz", "runs/"])
>>> mlexport.write(frames, "train.extxyz")
>>> mlexport.write(frames, "deepmd_data", fmt="deepmd")

Command line: ``vespaw export-ml -o train.extxyz runs/ md/frames.extxyz``
"""
from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path
from typing import Iterable, List, Sequence, Union

import numpy as np

__all__ = ["collect", "write", "theory_id", "SETTINGS_KEYS"]

#: frame info keys shown when frames of different theory are found
SETTINGS_KEYS = ("code", "xc", "hybrid_weight", "cutoff_ry", "kpts", "kshift",
                 "dispersion")

PathLike = Union[str, Path]


# ----------------------------------------------------------------------
_TOKEN_RE = re.compile(r"!([A-Za-z_][A-Za-z0-9_]*)")


def _blocks(text: str, name: str) -> List[str]:
    """The text of every block !NAME ... !END (nested blocks included)."""
    out = []
    toks = list(_TOKEN_RE.finditer(text))
    i = 0
    while i < len(toks):
        if toks[i].group(1).upper() == name:
            depth, j = 1, i + 1
            while j < len(toks) and depth:
                t = toks[j].group(1).upper()
                if t == "END":
                    depth -= 1
                elif t != "EOB":
                    depth += 1
                j += 1
            end = toks[j - 1].end() if depth == 0 else len(text)
            out.append(text[toks[i].start():end])
            i = j
        else:
            i += 1
    return out


def _norm(text: str) -> str:
    return " ".join(text.upper().replace('"', "'").split())


def theory_id(cntl_text: str, strc_text: str) -> str:
    """Hash of the input that fixes the level of theory: the !DFT block,
    the plane-wave cutoffs, every !SPECIES block and the k-point mesh.
    Atom positions, the cell and the SCF settings do not enter."""
    import hashlib
    parts = [_norm(b) for b in _blocks(cntl_text, "DFT")]
    parts += [_norm(b) for b in _blocks(cntl_text, "FOURIER")]
    parts += sorted(_norm(b) for b in _blocks(strc_text, "SPECIES"))
    parts += [_norm(b) for b in _blocks(strc_text, "KPOINTS")]
    return hashlib.sha256("|".join(parts).encode()).hexdigest()[:16]


def _settings_from_cntl(directory: Path) -> dict:
    """Functional, cutoff and k-points from the .cntl/.strc next to a
    results.h5 (the HDF5 file itself holds only provenance)."""
    out = {"code": "VESPAW"}
    cntls = sorted(directory.glob("*.cntl"))
    if len(cntls) != 1:
        return out
    text = cntls[0].read_text(errors="replace")
    m = re.search(r"!DFT\b[^!]*?\bTYPE\s*=\s*'([^']+)'", text, re.I | re.S)
    if m:
        out["xc"] = m.group(1).upper()
    m = re.search(r"\bEPWPSI\s*=\s*([0-9.EeDd+-]+)", text)
    if m:
        out["cutoff_ry"] = float(m.group(1).replace("D", "E").replace("d", "e"))
    m = re.search(r"!DISPERSION\b[^!]*?\bMETHOD\s*=\s*'([^']+)'", text, re.I | re.S)
    out["dispersion"] = m.group(1).upper() if m else "none"
    if re.search(r"!FOCK\b", text, re.I):
        out["xc"] = out.get("xc", "?") + "+FOCK"
    strc = cntls[0].with_suffix(".strc")
    if strc.exists():
        st = strc.read_text(errors="replace")
        out["theory_id"] = theory_id(text, st)
        if re.search(r"MODUS\s*=\s*'HYBRID'", text + st, re.I):
            out["xc"] = out.get("xc", "?") + "+ONSITE-HF"
        if re.search(r"!DFTU\b", st, re.I):
            out["xc"] = out.get("xc", "?") + "+U"
        m = re.search(r"!KPOINTS\b[^!]*?\bDIV\s*=\s*(\d+)\s+(\d+)\s+(\d+)", st, re.I | re.S)
        if m:
            out["kpts"] = " ".join(m.groups())
        m = re.search(r"!KPOINTS\b[^!]*?\bSHIFT\s*=\s*(\d+)\s+(\d+)\s+(\d+)", st, re.I | re.S)
        if m:
            out["kshift"] = " ".join(m.groups())
    return out


def _from_h5(path: Path):
    from . import Result
    res = Result.from_file(path)
    if res.schema_version < 2:
        raise ValueError(
            f"{path}: schema 1 (atoms in internal species-sorted order); "
            "rerun with a current VESPAW to get input order")
    atoms = res.to_atoms()
    atoms.info.update(_settings_from_cntl(path.parent))
    atoms.info["source"] = str(path)
    for k in ("vespaw_version", "git_revision"):
        if k in res.provenance:
            atoms.info[k] = res.provenance[k]
    # older schema-2 files have no converged flag: trust them like before
    atoms.info.setdefault("converged", True)
    return [atoms]


def _from_extxyz(path: Path):
    import ase.io
    frames = ase.io.read(path, index=":", format="extxyz")
    for i, a in enumerate(frames):
        a.info.setdefault("source", f"{path}@{i}")
    return frames


def _expand(sources: Iterable[PathLike]) -> List[Path]:
    out: List[Path] = []
    for s in sources:
        p = Path(s)
        if p.is_dir():
            out += sorted(p.rglob("*.h5"))
            out += sorted(q for q in p.rglob("*.extxyz"))
        elif p.exists():
            out.append(p)
        else:
            raise FileNotFoundError(p)
    return out


def collect(sources: Iterable[PathLike], converged_only: bool = True,
            allow_mixed: bool = False):
    """Reads labelled frames from results.h5 files, calculator datasets
    (extended XYZ) and directories. Returns a list of ase.Atoms, each with
    a SinglePointCalculator holding the labels."""
    frames = []
    for p in _expand(sources):
        if p.suffix == ".h5":
            frames += _from_h5(p)
        else:
            frames += _from_extxyz(p)
    if converged_only:
        kept = [a for a in frames if a.info.get("converged", True) in (True, "True", "T")]
        if len(kept) < len(frames):
            warnings.warn(f"dropped {len(frames) - len(kept)} frames whose SCF "
                          "did not converge (converged_only=False keeps them)")
        frames = kept
    groups = {}
    for a in frames:
        tid = a.info.get("theory_id")
        key = (str(tid),) if tid else tuple(str(a.info.get(k)) for k in SETTINGS_KEYS)
        if key not in groups:
            groups[key] = [a, 0]
        groups[key][1] += 1
    if len(groups) > 1:
        lines = "\n".join(
            f"  theory_id={a.info.get('theory_id')} "
            + ", ".join(f"{k}={a.info[k]}" for k in SETTINGS_KEYS if k in a.info)
            + f": {n} frames" for a, n in groups.values())
        msg = "frames with different settings (level of theory):\n" + lines
        if not allow_mixed:
            raise ValueError(msg + "\npass allow_mixed=True to export them together")
        warnings.warn(msg)
    return frames


# ----------------------------------------------------------------------
def _virial(atoms) -> np.ndarray:
    """-V * stress (eV), the virial of DeePMD and of extxyz 'virial'."""
    st = atoms.calc.results["stress"]
    if st.shape == (6,):
        xx, yy, zz, yz, xz, xy = st
        st = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
    return -atoms.get_volume() * st


def write(frames: Sequence, path: PathLike, fmt: str = "extxyz") -> Path:
    """Writes frames as extended XYZ (fmt='extxyz') or as DeePMD npy
    systems (fmt='deepmd', path is a directory)."""
    import ase.io
    path = Path(path)
    if fmt == "extxyz":
        for a in frames:
            if "stress" in a.calc.results:
                a.info["virial"] = _virial(a)
        ase.io.write(path, list(frames), format="extxyz")
        return path
    if fmt != "deepmd":
        raise ValueError(f"unknown format {fmt!r} (extxyz or deepmd)")
    type_map = sorted({s for a in frames for s in a.get_chemical_symbols()})
    systems = {}
    for a in frames:
        systems.setdefault(a.get_chemical_formula(mode="hill"), []).append(a)
    path.mkdir(parents=True, exist_ok=True)
    for formula, group in systems.items():
        # one atom order per system: DeePMD needs the same types per frame
        order = group[0].get_chemical_symbols()
        if any(a.get_chemical_symbols() != order for a in group):
            raise ValueError(f"{formula}: frames list the atoms in different orders")
        d = path / formula
        (d / "set.000").mkdir(parents=True, exist_ok=True)
        (d / "type_map.raw").write_text("\n".join(type_map) + "\n")
        (d / "type.raw").write_text("\n".join(str(type_map.index(s)) for s in order) + "\n")
        np.save(d / "set.000" / "box.npy", np.array([a.cell.array.ravel() for a in group]))
        np.save(d / "set.000" / "coord.npy", np.array([a.positions.ravel() for a in group]))
        np.save(d / "set.000" / "energy.npy", np.array([a.get_potential_energy() for a in group]))
        np.save(d / "set.000" / "force.npy", np.array([a.get_forces().ravel() for a in group]))
        if all("stress" in a.calc.results for a in group):
            np.save(d / "set.000" / "virial.npy", np.array([_virial(a).ravel() for a in group]))
    return path


# ----------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="vespaw export-ml",
        description="Export VESPAW results (results.h5, Vespaw(dataset=...) "
                    "files, directories) as MLIP training data.")
    ap.add_argument("sources", nargs="+", help="results.h5, .extxyz or directories")
    ap.add_argument("-o", "--output", required=True,
                    help="output file (extxyz) or directory (deepmd)")
    ap.add_argument("-f", "--format", default="extxyz", choices=("extxyz", "deepmd"))
    ap.add_argument("--all", action="store_true",
                    help="keep frames whose SCF did not converge")
    ap.add_argument("--allow-mixed", action="store_true",
                    help="allow frames of different functionals/cutoffs/k-points")
    args = ap.parse_args(argv)
    try:
        frames = collect(args.sources, converged_only=not args.all,
                         allow_mixed=args.allow_mixed)
    except (ValueError, FileNotFoundError) as exc:
        print(f"vespaw export-ml: {exc}", file=sys.stderr)
        return 1
    out = write(frames, args.output, fmt=args.format)
    print(f"{len(frames)} frames written to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
