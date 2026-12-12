"""Tests for vespaw.explore that need no VESPAW binary: seed generation,
the seed potentials, the rewritten decks and the grouping of endpoints.

    python -m unittest python/tests/test_explore.py
"""
import json
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

try:
    import spglib  # noqa: F401
    HAVE_SPGLIB = True
except ImportError:
    HAVE_SPGLIB = False

from vespaw import explore  # noqa: E402

CNTL = """!CONTROL
 !GENERIC NSTEP=300 DT=5.0 START=T !END
 !FOURIER EPWPSI=25. !END
 !DFT TYPE='PBE' !END
 !PSIDYN STOP=T
   !AUTO FRIC(-)=0.3 !END
 !END
!END
!EOB
"""

# NiO in the rocksalt conventional cell: 4 Ni on an fcc lattice
STRC = """!STRUCTURE
  !GENERIC LUNIT=7.881106 !END
  !OCCUPATIONS NSPIN=2 !END
  !LATTICE T= 1.0 0.0 0.0
              0.0 1.0 0.0
              0.0 0.0 1.0 !END
  !SPECIES NAME='NI' !END
  !SPECIES NAME='O_' !END
  !ATOM NAME='NI1' R= 0.0 0.0 0.0 !END
  !ATOM NAME='NI2' R= 0.0 0.5 0.5 !END
  !ATOM NAME='NI3' R= 0.5 0.0 0.5 !END
  !ATOM NAME='NI4' R= 0.5 0.5 0.0 !END
  !ATOM NAME='O_1' R= 0.5 0.0 0.0 !END
  !ATOM NAME='O_2' R= 0.0 0.5 0.0 !END
  !ATOM NAME='O_3' R= 0.0 0.0 0.5 !END
  !ATOM NAME='O_4' R= 0.5 0.5 0.5 !END
  !ORBPOT
    !POT ATOM='NI1' VALUE=0.1 TYPE='D' S=1 RC=2. !END
  !END
!END
!EOB
"""


def _pots(strc):
    """{(atom, type, has_S): value} of an ORBPOT block."""
    out = {}
    for m in re.finditer(r"!POT ATOM='(\w+)' TYPE='([\w-]+)'( S=1)? VALUE=(\S+)", strc):
        out[(m.group(1), m.group(2), bool(m.group(3)))] = float(m.group(4))
    return out


@unittest.skipUnless(HAVE_SPGLIB, "spglib not installed")
class TestExplore(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="vespaw_explore_"))
        (self.tmp / "nio.cntl").write_text(CNTL)
        (self.tmp / "nio.strc").write_text(STRC)
        self.deck = explore.Deck.read(self.tmp / "nio.cntl")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_orderings_of_fcc_cell(self):
        mags = [0, 1, 2, 3]
        orders = explore.magnetic_orderings(self.deck, mags)
        # 4 Ni of the conventional fcc cell: FM, one up-three-down, and the
        # AFM-I layered order (three layer directions are equivalent)
        self.assertEqual(len(orders), 3)
        self.assertEqual(orders[0], (1, 1, 1, 1))
        self.assertEqual(sorted(abs(sum(o)) for o in orders), [0, 2, 4])

    def test_seed_potentials_act_on_the_right_spin(self):
        mags, seeds = explore.make_seeds(self.deck, ["NI"], {"NI": 8}, max_seeds=50)
        s = next(x for x in seeds if x.orbitals and x.order == (1, 1, -1, -1))
        blk = explore.orbpot_block(self.deck, mags, s, electrons={"NI": 8})
        pots = _pots(blk)
        for name, sign in zip(["NI1", "NI2", "NI3", "NI4"], s.order):
            # spin seed: the majority spin is lowered (+VALUE raises spin up)
            self.assertAlmostEqual(pots[(name, "D", True)], -0.1 * sign)
            # Ni2+ d8: the minority channel holds 3 electrons
            occ = s.orbitals[name]
            self.assertEqual(len(occ), 3)
            for o in explore.D_ORBITALS:
                a, b = pots[(name, o, False)], pots[(name, o, True)]
                v_up, v_dn = a + b, a - b
                v_maj, v_min = (v_up, v_dn) if sign > 0 else (v_dn, v_up)
                self.assertAlmostEqual(v_maj, 0.0)
                self.assertAlmostEqual(v_min, -0.05 if o in occ else 0.05)

    def test_decks(self):
        explore.setup(self.tmp / "nio.cntl", self.tmp / "x", ["NI"], {"NI": 8}, max_seeds=4)
        man = json.loads((self.tmp / "x" / "manifest.json").read_text())
        self.assertEqual(len(man["seeds"]), 4)
        d = self.tmp / "x" / man["seeds"][0]
        s1, s2 = (d / "stage1.cntl").read_text(), (d / "stage2.cntl").read_text()
        self.assertIn("START=T", s1)
        self.assertIn("START=F", s2)
        self.assertIn("MIXER='VARIATIONAL'", s2)
        self.assertNotIn("!AUTO", s2)              # the user's PSIDYN block is replaced
        self.assertIn("!HDF5OUT READ=T FILE='results.h5' !END", s2)
        self.assertEqual(s2.count("!END"), s2.count("!") - s2.count("!END") - 1)  # balanced
        free, seed = (d / "free.strc").read_text(), (d / "seed.strc").read_text()
        self.assertNotIn("!ORBPOT", free)          # the user's ORBPOT is dropped
        self.assertEqual(seed.count("!ORBPOT"), 1)
        self.assertTrue(seed.rstrip().endswith("!END\n!EOB") or seed.rstrip().endswith("!EOB"))

    def test_fixed_spin(self):
        # fixed occupations keep the total spin: every order gets its own S
        explore.setup(self.tmp / "nio.cntl", self.tmp / "y", ["NI"], {"NI": 8},
                      orbital=False, max_seeds=10)
        man = json.loads((self.tmp / "y" / "manifest.json").read_text())
        self.assertTrue(man["fixed_spin"])
        self.assertEqual(man["site_moments"], [2.0] * 4)
        spins = set()
        for name in man["seeds"]:
            order = json.loads((self.tmp / "y" / name / "seed.json").read_text())["order"]
            for f in ("seed.strc", "free.strc"):
                txt = (self.tmp / "y" / name / f).read_text()
                s = float(re.search(r"SPIN\[HBAR\]=(\S+)", txt).group(1))
                self.assertAlmostEqual(s, sum(order))          # 2 muB per Ni -> S = sum/2*2
                self.assertEqual(txt.count("SPIN[HBAR]"), 1)
            spins.add(abs(sum(order)))
        self.assertEqual(spins, {4, 2, 0})                     # FM, 3:1, AFM
        # without electron counts a ferromagnetic order cannot be set up
        with self.assertRaises(ValueError):
            explore.setup(self.tmp / "nio.cntl", self.tmp / "z", ["NI"], orbital=False)
        # dynamic occupations with a free spin: the deck is left alone
        self.assertTrue(explore._spin_floats("!CONTROL !MERMIN TEMP[K]=300 !END !END"))
        self.assertFalse(explore._spin_floats("!CONTROL !MERMIN FIXS=T !END !END"))
        self.assertFalse(explore._spin_floats("!CONTROL !GENERIC !END !END"))

    def test_f_shell(self):
        mags, seeds = explore.make_seeds(self.deck, ["NI"], {"NI": "f2"}, max_seeds=50)
        s = next(x for x in seeds if x.orbitals)
        self.assertTrue(all(len(v) == 2 and v[0].startswith("F") for v in s.orbitals.values()))
        blk = explore.orbpot_block(self.deck, mags, s, electrons={"NI": "f2"})
        self.assertIn("TYPE='F' S=1", blk)

    def test_grouping(self):
        perms = explore._permutations(self.deck, 1e-3)
        a = dict(energy=-10.0, moments=[1.7, 1.7, -1.7, -1.7, 0, 0, 0, 0])
        b = dict(energy=-10.0002, moments=[-1.7, 1.7, -1.7, 1.7, 0, 0, 0, 0])   # equivalent
        c = dict(energy=-10.0002, moments=[1.7, 1.7, 1.7, 1.7, 0, 0, 0, 0])     # FM
        self.assertTrue(explore._same_state(a, b, perms, 1e-3, 0.1))
        self.assertFalse(explore._same_state(a, c, perms, 1e-3, 0.1))
        self.assertFalse(explore._same_state(a, dict(a, energy=-9.9), perms, 1e-3, 0.1))


if __name__ == "__main__":
    unittest.main()
