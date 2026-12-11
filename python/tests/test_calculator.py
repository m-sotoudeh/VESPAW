"""Tests for the ASE calculator vespaw.calculator.Vespaw (socket driver).

Runs real VESPAW calculations (a few minutes) and is skipped unless ASE is
installed and a VESPAW binary is found: $VESPAW_BIN_DIR/vespaw_fast.x, or
`vespaw` on the PATH. Run with

    VESPAW_BIN_DIR=bin/<arch> python -m unittest python/tests/test_calculator.py

The checks need no stored reference energies: one socket run must agree
with separate runs at the same geometries, and its forces with finite
differences of its own energies. MgO is used because its atoms are sorted
by species inside VESPAW, which tests the order mapping of the socket.
"""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "python"))

try:
    from ase.build import bulk
    HAVE_ASE = True
except ImportError:
    HAVE_ASE = False


def _command():
    bindir = os.environ.get("VESPAW_BIN_DIR")
    if bindir and (Path(bindir) / "vespaw_fast.x").exists():
        return str(Path(bindir) / "vespaw_fast.x") + " {cntl}"
    if shutil.which("vespaw"):
        return "vespaw {cntl}"
    return None


@unittest.skipUnless(HAVE_ASE, "ASE is not installed")
@unittest.skipUnless(_command() is not None, "no VESPAW binary found")
class TestSocketCalculator(unittest.TestCase):

    def setUp(self):
        from vespaw.calculator import Vespaw
        os.environ.setdefault("VESPAW_POT_DIR", str(REPO / "vespaw_pot"))
        self.tmp = Path(tempfile.mkdtemp(prefix="vespaw_ase_"))
        self.kw = dict(xc="PBE", cutoff=30, kpts=(2, 2, 2), ediff=1e-9,
                       raw={"PSIDYN": {"MIXTOL": 1e-12}}, command=_command())
        self.Vespaw = Vespaw
        atoms = bulk("MgO", "rocksalt", a=4.21, cubic=True)
        atoms = atoms[[5, 0, 7, 2, 1, 6, 3, 4]]          # O and Mg mixed
        rng = np.random.default_rng(1)
        atoms.positions += rng.normal(0.0, 0.05, atoms.positions.shape)
        self.atoms = atoms

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _fresh(self, atoms, name):
        with self.Vespaw(directory=str(self.tmp / name), **self.kw) as calc:
            a = atoms.copy()
            a.calc = calc
            return a.get_potential_energy(), a.get_forces()

    def test_socket_against_fresh_runs_and_finite_differences(self):
        h = 0.01                                          # Angstrom
        moved = self.atoms.copy()
        moved.positions[2] += [0.05, -0.03, 0.02]
        plus = moved.copy()
        plus.positions[2, 0] += h
        minus = moved.copy()
        minus.positions[2, 0] -= h
        with self.Vespaw(directory=str(self.tmp / "sock"), **self.kw) as calc:
            energies = {}
            for tag, a in (("start", self.atoms), ("moved", moved),
                           ("plus", plus), ("minus", minus),
                           ("back", self.atoms)):
                a = a.copy()
                a.calc = calc
                energies[tag] = (a.get_potential_energy(), a.get_forces())
                self.assertTrue(calc.results.get("converged", True))
        e_fresh, f_fresh = self._fresh(moved, "fresh")
        e_moved, f_moved = energies["moved"]
        # continued SCF = separate run at the same geometry
        self.assertAlmostEqual(e_moved, e_fresh, delta=1e-7)
        self.assertLess(np.abs(f_moved - f_fresh).max(), 1e-3)
        # same geometry again after the excursion
        self.assertAlmostEqual(energies["back"][0], energies["start"][0], delta=1e-7)
        # force on atom 3 (an Mg in VESPAW's internal order) = -dE/dx
        fd = -(energies["plus"][0] - energies["minus"][0]) / (2 * h)
        self.assertAlmostEqual(f_moved[2, 0], fd, delta=2e-3)


if __name__ == "__main__":
    unittest.main()
