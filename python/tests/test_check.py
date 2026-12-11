"""Tests of the pre-flight input check:  python3 -m unittest discover -s python/tests"""
import tempfile
import unittest
from pathlib import Path

from vespaw.check import check

STRC = """!STRUCTURE
  !GENERIC LUNIT[AA]=1.0 !END
  !OCCUPATIONS EMPTY=4 NSPIN=@NSPIN@ SPIN[HBAR]=0.0 !END
  !KPOINTS DIV=1 1 1 SHIFT=0 0 0 !END
  !LATTICE T= 0.0 2.715 2.715 2.715 0.0 2.715 2.715 2.715 0.0 !END
  !SPECIES NAME='SI' NPRO=2 2 1 LRHOX=4 RAD/RCOV=1.2
    !AUGMENT ID='SI_NDLSS_V0' EL='SI' ZV=4. TYPE='NDLSS'
             RBOX/RCOV=1.2 RCSM/RCOV=0.25 RCL/RCOV=0.7 0.7 0.7 0.7
      !GRID DMIN=1.E-6 DMAX=0.1 RMAX=10. !END
      !POT  POW=3. RC/RCOV=0.7 !END
      !CORE POW=2. RC/RCOV=0.7 !END
    !END
  !END
  !ATOM NAME='SI1' R= 0.0 0.0 0.0 !END
  !ATOM NAME='SI2' R= 1.3575 1.3575 1.3575 !END
!END
!EOB
"""
CNTL = """!CONTROL
  !GENERIC NSTEP=100 DT=5.0 START=@START@ !END
  !FOURIER EPWPSI=25. CDUAL=@CDUAL@ !END
  !DFT TYPE='@TYPE@' @DFTX@
@INNER@  !END
  !PSIDYN OPTIMIZER='DAV' MIXER='VARIATIONAL' SAFEORTHO=@SAFE@ STOP=T !END
@MERMIN@!END
!EOB
"""
GOOD = {"@NSPIN@": "1", "@START@": "T", "@CDUAL@": "4.0", "@TYPE@": "PBE",
        "@DFTX@": "", "@INNER@": "", "@SAFE@": "T", "@MERMIN@": ""}


def codes(**subs):
    d = dict(GOOD, **{"@" + k.upper() + "@": v for k, v in subs.items()})
    with tempfile.TemporaryDirectory() as t:
        c, s = CNTL, STRC
        for k, v in d.items():
            c, s = c.replace(k, v), s.replace(k, v)
        Path(t, "w.cntl").write_text(c)
        Path(t, "w.strc").write_text(s)
        return sorted(f.code for f in check(Path(t, "w.cntl")))


class TestCheck(unittest.TestCase):
    def test_clean(self):
        self.assertEqual(codes(), [])

    def test_placeholder(self):
        self.assertIn("INP-001", codes(type="@X@"))

    def test_unclosed(self):
        self.assertIn("INP-002", codes(inner="    !FOCK AEXX=0.25\n"))

    def test_typo(self):
        self.assertEqual(codes(dftx="GAMASUPER=T"), ["INP-010"])

    def test_fock_ntbo(self):
        c = codes(start="F", inner="    !FOCK AEXX=0.25 !END\n    !NTBO MODUS='HYBRID' !END\n")
        self.assertIn("INP-020", c)

    def test_fock_gammasuper(self):
        self.assertIn("INP-021", codes(start="F", dftx="GAMMASUPER=T",
                                       inner="    !FOCK AEXX=0.25 !END\n"))

    def test_fock_warnings(self):
        c = codes(cdual="2.0", inner="    !FOCK AEXX=0.25 !END\n")
        self.assertIn("INP-023", c)
        self.assertIn("INP-024", c)

    def test_scan(self):
        self.assertIn("INP-030", codes(type="SCAN"))
        self.assertNotIn("INP-030", codes(type="SCAN", dftx="TSCANDELOC=T"))

    def test_mermin(self):
        self.assertIn("INP-031", codes(mermin="  !MERMIN T[K]=1000. !END\n"))
        self.assertEqual(codes(safe="F", mermin="  !MERMIN T[K]=1000. !END\n"), [])
        # a block switched off with READ=F is ignored, as by the code
        self.assertEqual(codes(mermin="  !MERMIN READ=F T[K]=1000. !END\n"), [])

    def test_gammasuper_spinor(self):
        self.assertIn("INP-032", codes(nspin="3", dftx="GAMMASUPER=T"))

    def test_switched_off_block(self):
        self.assertEqual(codes(inner="    !FOCK_OFF AEXX=0.25 !END\n"), [])


if __name__ == "__main__":
    unittest.main()
