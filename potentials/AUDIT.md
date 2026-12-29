# potentials setup audit

**Which setup to use:** `potentials/RECOMMENDED.txt` lists one setup per element. The YAML front end
(`vespaw_convert`) takes these first, so an element without an explicit setup gets the recommended one.
Files not listed there are older versions or candidates. Do not use them for production runs.

## Solid-state benchmark (2026-12-02)

Protocol: ACWF unaries, PBE, fcc and bcc, 7 volumes
at 94-106 % of the all-electron V0, 80 Ry, Mermin 500 K, k-spacing 0.15/AA (one mesh for all 7 volumes,
set at V0, as in ACWF), Birch-Murnaghan fit.
Reference: the all-electron average of the ACWF verification (Bosoni et al., Nat. Rev. Phys. 6, 45 (2024)).
dV is the error of the equilibrium volume. nu is the ACWF metric (weights 1, 1/20, 1/400 on V0, B0, B1),
so nu is dominated by the volume error: nu 1 is roughly 1 % in V0. Grades: excellent < 0.1, good < 0.33,
fair < 1, poor >= 1 (nu of the worse of fcc and bcc).

The VASP columns repeat the same protocol with VASP 6.4.2 and the recommended PBE.54 POTCAR
(ENCUT = max(500 eV, 1.3 ENMAX)), so they separate protocol effects (smearing, k-points) from
setup errors. VASP Cu, for example, sits at +1 % in this protocol. A dash means not run yet.

Every run also passes the runtime ghost check (SCF-404, `doc/ERRORS.md`): a setup whose
self-consistent state collapses into a ghost state stops with exit code 4 instead of returning
a wrong energy.

### Changes on 2026-12-02

- **18 new semicore setups `<el>_hbs_sc_v2`** (Fe Co Ni Cu Ag As Se Br Re Os Ir Au Sb Te I Bi Po At):
  all matching radii 0.5 RCOV, the semicore shell in the valence. 3d metals: 3s3p in the valence
  (Cu ZV 19). 5d metals: the whole n=5 shell plus 4f (Re 29, Os 30, Ir 31, Au 33), as in
  `pt_hbs_sc_v1`. A 5p shell without 5s does not build. p-block elements with the filled d shell in
  the valence need a single p projector or p radius 0.6 RCOV: two p projectors at 0.5 give a p ghost.
  Each file header lists the old and new benchmark error. Most v1 setups of these elements
  overbound by 2-12 % in volume (frozen shallow core).
- `bi` with p radius 0.6 passed the atomic ghost test but collapsed in the solid (occupied bands
  at -230 eV). It was rejected (the single-projector version is used) and is the reason for the
  SCF-404 runtime check.
- `ta_ndlss_sc_v0`, `w_ndlss_sc_v0` and `am_ndlss_sc_v0` are broken in solids. Ta and W now use
  `ta_hbs_v1` and `w_hbs_v1`. Am has no working setup yet.
- **5 more semicore setups `<el>_hbs_sc_v2`** (Sc Ti Cr Mn Ca, fe_hbs_sc_v2 recipe, 3s3p in the
  valence, radii 0.5 RCOV) replace the `ndlss_sc_v0` setups, which were 1.3 to 3 % too large.
  All five are now within 0.11 % of the all-electron volume in fcc and bcc.
- `fr_ndlss_sc_v0` has ZV=1 (no semicore) despite its name.
- **9 more semicore setups (2026-12-03).** `zn_hbs_sc_v2` and `cd_hbs_sc_v2` (ZV 20, n=3/4 shell
  in the valence), `hg_hbs_v2` (ZV 34, whole n=5 shell plus 4f), and `<el>_hbs_sc_v2` for Ga Ge In Sn (ZV 21/22, Zn/Cd
  template) and Tl Pb (ZV 35/36, Au template), all radii 0.5 RCOV with the full semicore shell.
  Earlier p-block candidates failed: two p projectors at 0.5 ghost, at 0.6 Ga gave -2 % and Tl
  -3.5 %. Volume error fcc/bcc (VASP _d in brackets): Ga +0.05/+0.15 (+0.07/+0.07),
  Ge +1.26/+0.78 (+1.38/+0.63), In +0.13/+0.45 (+0.08/+0.48), Sn +0.95/+0.67 (+0.96/+0.58),
  Tl +0.25/+0.29 (-0.35/-0.22), Pb +0.41/+0.45 (-0.00/-0.25), Zn +0.3/+0.3 (+0.5),
  Cd -0.4/+0.2 (-0.1/+0.5), Hg +2.2/+4.3 (+2.0/+4.1).
- **7 NDLSS 5d setups `<el>_ndlss_sc_v1` (2026-12-04)** for Hf Ta W Re Os Ir Au (whole n=5 shell
  plus 4f in the valence, radii 0.5 RCOV) replace the HBS v1/v2 setups. Volume error fcc/bcc
  (HBS before, VASP in brackets): Hf +0.17/+0.26 (+0.46/+0.57; -0.54/-0.30), Ta +0.29/+0.27
  (+1.06/+1.26; +0.06/+0.08), W +0.38/+0.15 (+1.00/+1.12; +0.16/+0.06), Re +0.37/+0.03
  (+0.73/+0.50; -), Os +0.61/+0.54 (+1.09/+1.07; +0.12/-0.08), Ir +0.90/+0.58 (+1.44/+1.03;
  +0.37/-0.03), Au +0.63/+0.78 (+0.99/+1.11; -0.12/+0.01). Pt +0.67/+1.04 (+1.13/+1.52; -0.21/+0.18), bcc fit noisy (B1 < 0), promoted 2026-12-04.
  The W file keeps NAME='W_'.
- **`au_hbs_v2` and `pd_hbs_v2` (2026-12-04)**: the v1 small-valence setups (Au ZV 11, Pd ZV 10)
  rebuilt with `MATCHAE=T`. Volume error fcc/bcc (VASP in brackets): Au -0.34/-0.23 (-0.12/+0.01),
  B1 5.95 exact, replacing `au_ndlss_sc_v1` (+0.63/+0.78). Pd +0.18/-0.09 (-0.10/-0.50), replacing
  the untested `pd_ndlss_v0`. Benchmarked with `MIXER='PULAY'`: before the mixer fix of
  2026-12-04 the default VARIATIONAL mixer stalled on 7 of 14 Au points. Since the fix it converges
  (Au fcc 111 iterations, energy equal to Pulay within 0.01 meV).
  The same small-valence MATCHAE test for the other heavy d metals (ZV in brackets) overbinds and is
  not used: Ta(5) -0.39/-0.04 with B0 +6/+11 %, W(6) -0.41/-0.34 with B0 +8/+7 %, Re(7)
  -0.58/-0.83, Os(8) -0.52/-0.80, Ir(9) -0.32/-0.54, Ag(11) +0.46/-0.99 (bcc fit B1 21).
  NDLSS v1 stays for Hf-Ir and Pt, `ag_hbs_sc_v2` for Ag.
- **`hg_hbs_v2` restored (2026-12-04).** The benchmark above was run (2026-12-01/02) with a ZV 34
  setup. On 2026-12-03 the file was overwritten by a ZV 12 candidate that fails the setup ghost
  test (p overlap not positive definite) and was never benchmarked. The ZV 34 setup is back. The
  ZV 12 file is kept as `candidates/hg_hbs_zv12_ghost`.
- **MATCHAE re-benchmark of the HBS setups (2026-12-05).** The 19 recommended HBS setups whose
  AE-PS partial-wave difference beyond RCOV is at least 1e-4 (all others are below 1e-4, most about
  1e-6, where MATCHAE changes nothing) were rerun with `MATCHAE=T` and the default VARIATIONAL mixer
  (266 points, all converged except 4 slow Ra points that hit the 2 h limit). Volume error fcc/bcc,
  current -> MATCHAE. Better, promoted: Ac -1.06/-1.10 -> -0.14/-0.16 (`ac_hbs_sc_v2`), As
  -0.81/-0.49 -> -0.58/-0.22 (`as_hbs_sc_v3`, VASP -0.65/-0.29), Bi -0.99/-0.90 -> -0.83/-0.68
  (`bi_hbs_sc_v3`), I +1.59/+0.86 -> +1.29/+0.65 (`i_hbs_sc_v3`), Pr -1.92/-2.60 -> -1.57/-2.16
  (`pr_hbs_sc_v2`). Worse, not used: At, Br, Pa, La, Ce, Np, Pu, Th (+0.4 %), U (-0.18/-0.65 ->
  +1.08/+0.72). Mixed (one structure better, one worse) or unchanged: Po, Ra, Sb, Se, Te. MATCHAE shifts volumes by 0.1-0.4 % in
  either direction (Ac 0.9 %), so it stays opt-in and is not the HBS default. The 1-2.5 % errors of
  the lanthanides and actinides are not from the partial-wave tail. Test files:
  `candidates/<stem>_mae`.
- **Two f projectors for the lanthanides and actinides (2026-12-07).** The `*_hbs_sc_v1` f setups had
  one f projector (`NPRO=2 2 2 1`), while the VASP POTCARs use two. With `NPRO=2 2 2 2` the open-shell
  f elements move from about +2.5 % (Ce, Gd-Tm, Np, Cm) or -1.5 to -2 % (Pr, Nd, Pm) to within about
  1 %. Volume error fcc/bcc, old -> new: La +1.40/+0.78 -> +0.33/+0.01, Ce +2.17/+1.17 -> -0.34/-0.86,
  Pr -1.57/-2.16 -> +0.27/+0.68, Nd -1.53/-2.24 -> +0.49/+0.55, Pm -1.28/-1.82 -> +1.02/+1.14, Gd
  +2.34/+0.39 -> +0.45/-1.51, Tb +2.59/+1.20 -> -0.88/-1.34, Dy +2.70/+1.87 -> -0.94/-1.39, Ho
  +2.67/+2.17 -> -1.10/-0.44, Er +2.80/+2.37 -> -0.45/-0.53, Tm +2.66/+3.03 -> -0.07/-0.11, Np
  +1.58/+1.74 -> -0.12/-0.13, Pu +0.39/+0.41 -> -0.29/-0.34, Cm +2.62/+2.76 -> -0.15/-0.05. Promoted as
  the next version of each file. Not promoted (worse or no better): Eu, Pa, Th, U, and Sm (-0.83/-2.15 -> +1.33/+2.23). The E(V) points of
  the late lanthanides scatter by 0.3-0.5 meV on very shallow curves (old and new setups alike), so
  their nu and B1 are noisy, the volumes are judged by the mean error of fcc and bcc. Eu-Tm (and Sm)
  were benchmarked with `MIXER='PULAY'`: the default VARIATIONAL mixer stalls on them (energy flat to
  1e-9 H, residual stuck). Diagnosed 2026-12-07 on Gd fcc: not a trap. VARIATIONAL reaches the
  Pulay energy but slowly (energy within 1e-6 H after about 65 iterations, Pulay converges in 41), and
  its stop rule never fires because rejected trials (only about 3e-7 H above the best energy) keep
  interrupting the two clean steps the energy criterion needs. LDA and Kerker off behave the same.
  Decision: no change to the mixer. **Use `MIXER='PULAY'` for Eu-Tm**, as in the benchmark (`sm_hbs_sc_v1` converges with the default).
- **VASP f elements (2026-12-07).** Same-protocol VASP for La-Lu and Ac-Cm needs `ALGO=All` (Davidson
  diverges on Gd, the old VASP Gd row was 60 unconverged steps). The actinides and Lu agree with the
  all-electron reference within 0.4 %. With the 4f in the valence and no spin polarization the VASP
  POTCARs are 9-13 % too small for Gd-Tm and fail for Yb, so for those elements the all-electron
  reference, not VASP, is the target.
- **One k-mesh per EOS (2026-12-08).** `acwf.py` chose the k-mesh from the k-spacing at every
  volume, so 301 of 483 EOS sets changed mesh inside the EOS (Gd fcc 16^3 -> 15^3 next to the minimum).
  The mesh is now set at V0 for all 7 volumes, as in ACWF. The 216 affected points of the recommended
  setups were rerun (old results kept as `x.prot.oldmesh`). The energy steps were 0.03-0.4 meV. The soft
  metals moved most: Li -4.92/-1.05 -> -1.40/-1.54 %, K -1.01/-0.35 -> +0.20/+0.25 %, H +1.73/+0.80
  -> +0.54/+0.46 %, Mg -0.54 -> +0.27 % (fcc), Na +0.81 -> +0.12 % (bcc). The f metals moved by at most
  0.2 %. The VASP columns still use the per-volume mesh (VASP KSPACING), so VASP Li_sv (-3.46 % fcc) is
  affected the same way.
- **Promoted 2026-12-08.** `li_hbs_sc_v1` (HBS, 1s in valence, ZV 3, radii 0.5 RCOV, as VASP Li_sv):
  -1.40/-1.54 -> +0.08/-0.06 % (radii 0.7: +0.36/+0.22 %). Two f projectors with `LRHOX=6` (l up to 6 in
  the one-center density, as VASP LMAXMIX=6): Eu `eu_hbs_sc_v2` +2.58/-0.89 -> +0.24/+0.40 %, Sm
  `sm_hbs_sc_v2` -0.84/-2.21 -> -0.46/+1.39 %, Yb `yb_hbs_sc_v1` (HBS 5s5p semicore from the Lu
  recipe, ZV 24) +5.26/+6.26 -> +0.84/+0.85 % (LRHOX=4 gives +0.84/+0.96 %), Am `am_hbs_sc_v1` (from
  `cm_hbs_sc_v2`, ZV 17) +0.27/+0.29 % (VASP -0.46/-0.43 %; the old `am_ndlss_sc_v0` stops at start).
  Without LRHOX=6 two f projectors made Eu worse (+4.13/+1.81 %). Sm, Eu and Yb were benchmarked with
  `MIXER='PULAY'`, Am with the default. LRHOX=6 on Gd gives -2.37/-1.96 % (`gd_hbs_sc_v2`: +0.46/-1.51 %),
  but the late-lanthanide E(V) curves span only 5-10 meV over the EOS range and dropping one point moves
  Gd fcc V0 by up to 2.9 %, so Gd-Tm keep LRHOX=4 until a denser k-mesh decides.
- **Oxide pilot (2026-12-09).** ACWF oxides (X2O XO X2O3 XO2 X2O5 XO3, all-electron reference of the
  ACWF verification) with the library O setup (`o_ndlss_v0`). The semicore 3d and La setups are within
  0.16 % in every oxide that converged: XO Ti +0.10, Mn -0.03, Fe +0.02, Co +0.01, Ni +0.05, Cu +0.03,
  Zn +0.09, La -0.07, Ca +0.16 %, X2O Ti +0.08, Mn -0.03, Co -0.06, Ni -0.07, Cu +0.07, Zn -0.04,
  La -0.06, Ca +0.15 %, bulk moduli within 1.5 %. So O is fine. The light metals without semicore are
  too small in oxides although their metals are fine: `al_ndlss_v0` -0.8 to -1.1 % (all six oxides),
  `mg_ndlss_v0` -0.85 to -3.0 % (MgO -2.38 %), `be_ndlss_v0` +0.2 to +0.9 %, `si_ndlss_v0` -0.2 to -0.7 %.
  Putting the outer core shell in valence (HBS, radii 0.5 RCOV) fixes them, promoted:
  `al_hbs_sc_v1` (ZV 11, metal +0.40/+0.39 %, AlO -0.21, Al2O3 +0.06, AlO2 +0.00 %),
  `mg_hbs_sc_v1` (ZV 10, metal +0.20/+0.05 %, Mg2O +0.13, MgO +0.13, MgO2 -0.01 %),
  `be_hbs_sc_v1` (ZV 4, metal +0.06/+0.16 %, Be2O -0.22, BeO +0.02, BeO2 -0.18 %).
  The Si semicore candidate (`candidates/si_hbs_sc_a`, ZV 12) gives SiO -0.11, Si2O3 -0.05, SiO2
  +0.07 % but metal +0.61/+0.16 % (now -0.12/-0.37 %) at three times the electrons. Added as the
  option `si_hbs_sc_v1` for oxides and silicates, the default stays `si_ndlss_v0`.
  The transition-metal oxides in the low-symmetry X2O3, XO2, X2O5 and XO3 cells mostly time out
  (2 h, about 600 s per SCF step for 14-atom Cu2O5, energy swings of 1e4 eV in the first steps) and
  were dropped from the pilot.
- **I and the noble gases (2026-12-09).** `i_hbs_v2` (ZV 7, as VASP I, HBS with MATCHAE=T): +1.28/+0.65
  (`i_hbs_sc_v3`, ZV 17) -> +0.36/-0.01 % (VASP I -0.34/-0.52 %). The semicore NDLSS candidate stops with
  the ghost check. Ge, Sn, Sb and Se are graded poor but agree with VASP in the same protocol within
  0.2 %, so their setups are kept. The noble-gas v0 setups (NDLSS, one projector per channel, radii 0.7)
  were replaced by HBS with MATCHAE=T, two s and p partial waves: radii 0.5 RCOV for Ne +18.36/+17.90 ->
  +0.06/+0.09 %, Ar +1.21/+1.22 -> +0.46/+0.40 %, Kr +4.48/+4.54 -> +0.13/-0.03 %, Xe +1.41/+1.44 ->
  -0.29/+0.30 %, Rn +2.47/+2.48 -> -0.37/-0.01 %, and radii 0.4 for He +6.19/+5.25 -> +0.44/+0.50 %
  (radii 0.7 give +1 to +4 %, He 0.3 gives a noisy E(V) at 80 Ry).
- **LRHOX=6 for Gd decided (2026-12-09).** At k-spacing 0.10/AA (23^3) the Gd E(V) is smooth (V0
  jackknife spread 0.1-0.4 %): LRHOX=4 (`gd_hbs_sc_v2`) +0.06/-1.42 %, LRHOX=6 -2.05/-2.16 %. So LRHOX=6
  makes Gd about 1.5 % smaller, and Gd-Tm keep LRHOX=4. Sm, Eu and Yb keep LRHOX=6 (their benchmark).
- **Fr (2026-12-09).** `fr_ndlss_sc_v0` had ZV 1 despite its name. `fr_hbs_sc_v1` (6s6p7s, ZV 9, the
  `cs_hbs_sc_v1` recipe): -2.24/-2.62 -> +0.19/-0.10 %.
- **Lanthanides at k-spacing 0.10/AA (2026-12-11).** The recommended Pm, Sm, Tb, Dy and Ho setups at
  0.10/AA (22^3-25^3) give the same volumes as at 0.15/AA within 0.2 %: Pm +1.06/+1.28, Sm -0.49/+1.54,
  Tb -1.06/-0.95, Dy -0.95/-1.16, Ho -0.92/-0.77 %. So their 1 % errors are setup errors, not k-point
  noise (Sm and Tb bcc stay noisy, V0 jackknife spread 5 %). Non-spin-polarized with the 4f in the
  valence, where the VASP POTCARs are 3-13 % off.
- **Alkali and alkaline-earth oxides (2026-12-11).** XO and X2O: the NDLSS semicore setups of K, Rb and
  Sr are fine in the metal but 2-4 % too large in the oxides. The `ca_hbs_sc_v2` recipe (HBS, radii 0.5
  RCOV, NPRO 2 2 2, LAMBDA 6) fixes them, promoted (fcc/bcc/XO/X2O):
  `k_hbs_sc_v1` +0.20/+0.25/+3.78/+4.10 -> -0.06/-0.01/-0.35/+0.19 %,
  `rb_hbs_sc_v1` -0.04/-0.13/+2.55/+2.71 -> -0.13/-0.22/-0.26/+0.31 %,
  `sr_hbs_sc_v1` +0.30/+0.21/+2.25/+2.55 -> -0.20/-0.32/+0.26/+0.35 %.
  Cs and Ba already use this recipe and are still too large in the oxides: `cs_hbs_sc_v1` XO +0.77,
  X2O +1.37 %, `ba_hbs_sc_v1` XO +1.16, X2O +1.86 % (metals within 0.3 %). The f channel decides:
  one f projector or radii 0.4 RCOV help little (Cs XO/X2O +0.61/+1.08 and +0.24/+0.96 %, Ba radii 0.4
  +0.25/+0.51 %), two f projectors (NPRO 2 2 2 2) fix them, promoted (fcc/bcc/XO/X2O):
  `ba_hbs_sc_v2` +0.06/-0.04/+1.16/+1.86 -> -0.18/-0.13/-0.07/-0.14 %,
  `cs_hbs_sc_v2` +0.28/+0.07/+0.77/+1.37 -> +0.21/+0.13/-0.75/+0.02 %.
  For Cs the hypothetical rock-salt CsO (Cs2+) overshoots to -0.75 %, radii 0.4 with two f projectors
  gives the same (-0.84/-0.01 %); the real oxide Cs2O is exact. MATCHAE=T was not finished (slow).
- **Oxides of the remaining elements (2026-12-11, in progress).** XO and X2O so far: H -0.11/+0.17,
  B -0.38/-0.37, C -0.28/-0.33, N -0.33/-0.34, F -0.21/-0.32, P -0.28/-0.06, S -0.26/-0.02,
  Cl XO -0.13 %. The noble-gas oxides are barely bound (B0 0.4-14 GPa, E(V) spans 1-3 meV over the
  EOS range): He -2.39/-0.11, Ne -3.79/-2.42, Ar +0.47/-1.18 %, with clean fits (jackknife spread
  0.2-0.8 %), so a sub-meV energy error moves V0 by percent; their metal benchmarks are within 0.5 %.
  Continued 2026-12-12/13: Cl2O -0.19, Ga -0.09/-0.19, Ge -0.01/+0.07, As -0.14/+0.06,
  Se -0.06/+0.04, Br +0.01/+0.14, Kr +0.22/-1.09 (noble gas), Nb +0.36/+0.27, Mo +0.36/+0.24,
  Tc +0.35/+0.32, Ru +0.28/+0.18, Rh +0.21/+0.18, Ag +0.18/+0.15, Cd +0.27/+0.09, In +0.02/+0.19,
  FO -0.20 %. The dense-k X2O points of Cl Ga Ge Se Br took 1-3 h (2 threads) and were rerun
  without the 2 h limit. The 4d metals sit at +0.2 to +0.4 % in both oxides.
- **Pd with semicore (2026-12-13).** `pd_hbs_v2` (ZV 10) gives PdO +1.62 % with B0 +35 % and a
  ghost-state collapse at the largest Pd2O volume, and its oxide SCF stalls (more than 100 steps).
  `pd_hbs_sc_v1` adds the 4s4p shell (ZV 18, the `ag_hbs_sc_v2` recipe, radii 0.5 RCOV, LAMBDA 6):
  fcc/bcc/XO/X2O +0.18/+0.19/+1.62/-0.03 -> +0.29/+0.30/+0.23/+0.09 %, B0 within 1.2 %.
- **5d setups with two f projectors (2026-12-15).** The full-shell 5d setups (`*_ndlss_sc_v1` for
  Hf-Pt, `hg_hbs_v2`) carry 4f in the valence but had one f projector (`NPRO=2 2 2 1`), which only
  describes the 4f shell. The PAW minus all-electron phase shift at RCOV (setup report, `phase_check.py`)
  was 1e-4 rad for s, p, d but -0.005 to -0.06 rad for f in the valence window, and it grew with the
  radius like the volume error (Os fcc: radius 0.45/0.5/0.6 RCOV gave +0.25/+0.46/+1.25 %, 0.4 a ghost).
  With `NPRO=2 2 2 2` the f error drops below 3e-4 rad, no ghost. Volume error fcc/bcc, fixed k-mesh,
  old -> new (VASP PBE.54 in brackets): Hf +0.17/+0.26 -> -0.13/-0.11 (-0.40/-0.33), Ta +0.29/+0.27 ->
  -0.17/-0.21 (-0.02/-0.01), W +0.38/+0.15 -> -0.05/-0.31 (+0.15/+0.06), Re +0.37/+0.03 -> -0.14/-0.18
  (+0.44/+0.54), Os +0.46/+0.63 -> -0.18/-0.09 (-0.09/-0.02), Ir +0.69/+0.67 -> -0.09/-0.05
  (+0.15/+0.07), Pt +0.66/+0.76 -> -0.13/-0.05 (-0.28/-0.13), Hg +2.2/+4.3 -> +0.28/+1.05 (+2.00/+3.31).
  Promoted as `<el>_ndlss_sc_v2` and `hg_hbs_v3`. This resolves the 5d offset under Open. Au (`au_hbs_v2`,
  ZV 11, no 4f) has an f error of 2e-4 rad and is unchanged. The Hg error was a setup error, not the
  protocol: VASP Hg has the same +2/+3 %, which made it look like one. Oxides (2026-12-24): all 48
  (6 oxides x 8 elements) are excellent (20) or good (28), none poor. V0 within -0.20 to +0.21 %, nu
  0.02 to 0.28, the largest Hg XO3 (0.28) and Ta X2O (0.23). Full fits in `fit_80ry.txt`.
- **Slow SCF for Pt X2O3, Pt X2O5 and Os X2O5 (2026-12-21, closed 2026-12-24).** At 80 Ry with
  Mermin 500 K these oxides need 100-136 SCF iterations at 12-16 min each, and several points ran into
  the 20 h limit with the energy nearly flat. With a 30 h limit every point converged normally (up to
  24 h). `acwf.py fit --accept-stalled` was added for this case (last SCF energy of a timed-out point
  with at least 20 iterations and a last-5 spread within 1e-4 eV per cell), but no point needed it.
- **Au oxides rerun with the Pulay mixer (2026-12-25).** 8 of the 14 Au XO/X2O points stopped at the
  300-iteration limit with the VARIATIONAL mixer, energy flat (last-5 spread 4e-6 to 1.6e-4 eV) but the
  residual stuck at 3e-5. With `MIXER='PULAY'` they converge in 24-36 iterations. The stalled energies
  were 0.02 to 1.8 meV per cell above the converged ones, so a flat SCF energy is no proof of
  convergence and `--accept-stalled` must not be used. The original decks are kept as `x.cntl.varmix`.
- **XO and X2O for 41 more elements (2026-12-26).** Recommended setups of H-Ne, P-Ar, Ga-Kr, Nb-Xe
  (4d, without Y Zr), Au-Rn, Fr, Ra, Ac and Lu, 82 oxides at 80 Ry (full fits in `fit_80ry.txt`).
  On the scale of the Results table: 13 excellent, 36 good, 23 fair, 10 poor. The poor ones are the
  noble-gas oxides He XO/X2O, Ne XO/X2O, Ar X2O and Kr X2O, where B0 is small and nu is ill-conditioned,
  and two real setup errors: Fr (+1.5/+1.7 %) and Lu (+2.1/+1.4 %). Lu carries the full 4f shell with one f
  projector, the case that the second f projector fixed for Hf-Hg. Both fixed on 2026-12-27 (next entry). Fair oxides follow the volume offset of the metal (Au, Bi, Pb, Tl, Te, Xe -0.4 to +0.9 %).
- **Bench binary updated (2026-12-26).** The 24-core box now runs a build of `4de8143` with the
  VARIATIONAL stagnation reset (`cba0c15`). On the stalled Au XO v1 deck it converges in 49 iterations to
  within 3 micro-eV of Pulay (old binary: 300 iterations, 0.9 meV high), and Au XO v3 reproduces the
  old converged energy to 1.2 micro-eV (61 instead of 78 iterations). Lanthanide and actinide oxides
  (`oxB`) from Eu on run with the new binary.
- **Lu and Fr with two f projectors (2026-12-27).** `lu_hbs_sc_v1` carried the 4f shell with one f
  projector (NPRO 2 2 2 1), `fr_hbs_sc_v1` had no f projector (NPRO 2 2 2), the Cs and Ba pattern of
  2026-12-11. With NPRO 2 2 2 2 (otherwise unchanged), promoted (fcc/bcc/XO/X2O, nu in brackets):
  `lu_hbs_sc_v2` +0.27/+0.33/+2.13/+1.35 -> -0.18/-0.07/+0.13/-0.08 % (0.19/0.08/0.18/0.08),
  `fr_hbs_sc_v2` +0.19/-0.10/+1.53/+1.72 -> +0.13/-0.15/-0.53/-0.10 % (0.14/0.17/0.55/0.11).
  Fr XO (hypothetical rock-salt FrO) overshoots to -0.53 % (fair), as CsO does with `cs_hbs_sc_v2`.
  An NDLSS Lu with two f projectors (`candidates/lu_nd_f2`) is as good on XO (+0.08 %) but worse on
  the metals (-0.28/-0.21 %) and was not promoted. The fcc/bcc columns of the Results table for Lu and
  Fr now show the v2 fits.
- **XO and X2O of the lanthanides and actinides (2026-12-29).** Recommended setups of Ce-Yb and Th-Cm,
  40 oxides at 80 Ry with the new bench binary, all 280 points converged (full fits in `fit_80ry.txt`).
  7 excellent, 15 good, 18 fair, none poor, all within 0.7 %. XO (V0 error, %): Ce -0.17, Pr +0.28, Nd
  +0.19, Pm +0.19, Sm +0.03, Eu +0.49, Gd +0.04, Tb -0.02, Dy -0.05, Ho -0.08, Er -0.07, Tm -0.01, Yb
  +0.49, Th +0.46, Pa +0.06, U -0.63, Np -0.46, Pu -0.53, Am -0.26, Cm -0.57. X2O: Ce -0.23, Pr -0.02,
  Nd -0.13, Pm -0.16, Sm -0.14, Eu +0.40, Gd -0.31, Tb -0.32, Dy -0.37, Ho -0.42, Er -0.38, Tm -0.30, Yb
  +0.68, Th +0.63, Pa +0.43, U -0.34, Np -0.31, Pu -0.47, Am -0.13, Cm -0.50. Eu and Yb follow their
  metals (+0.2 to +0.9 %). Two small systematic trends: X2O of Gd-Tm is 0.3-0.4 % too small while XO is
  exact, and the Np, Pu and Cm oxides are 0.3-0.6 % too small (Am -0.26/-0.13) with metals within 0.35
  %. Th and Pa X2O are 0.2-0.5 % larger than their metals. No oxide shows the 1.4-2 % error of Lu and Fr
  v1. The untested Bk-Ha setups have no oxides.
- **XO and X2O of Li, Na, Sc, V, Cr, Y, Zr (2026-12-29).** These 98 points ran on 2026-12-09/10 (old
  bench binary, all converged) and had not been fitted. XO/X2O: Li -0.21/-0.07, Na -0.06/+0.13,
  Sc +0.11/+0.10, V +0.05/+0.16, Cr -0.01/+0.02, Y +0.37/+0.19, Zr +0.36/+0.22 %. 5 excellent, 7 good,
  2 fair (Y XO, Zr XO, which follow the 4d offset of +0.2 to +0.4 %). The last two gaps were run the
  same day: Al X2O (not made before, Al had XO, XO2, X2O3) -0.19 % (good), and Fe X2O, whose points v1,
  v2, v6 had stopped at the old 2 h limit at 54 iterations, now converged in 5300-6300 s: +0.04 %
  (excellent). With this, every tested element has XO and X2O. A table of all recommended setups is
  in `VERIFICATION.md`.
- **VASP references with one k-mesh (2026-12-14).** The VASP decks set KSPACING per volume, so the
  mesh changed inside the EOS and put steps into E(V) (negative B1 for some 5d metals). `vasp_eos.py`
  now uses one mesh from the V0 cell, as `acwf.py`. The 5d VASP columns were rerun: Os, Ir, Pt, Au
  within 0.3 %. VASP Re_pv runs with the new decks (+0.44/+0.54 %); why the old
  Re decks failed was not traced.
- Rejected and untested candidate setups are kept in the development repository, not in the release.

### Open

- **Update 2026-12-04.** The NDLSS 5d setups (`*_ndlss_sc_v1`) remove most of the 5d offset:
  +0.03 to +0.4 % for Hf-Re, +0.5 to +0.9 % for Os Ir Au. The HBS construction is the main source.
  Separately, small-valence HBS setups failed because HBS matched the pseudo partial waves to the
  node-reduced waves, whose missing core-orthogonality tail (about 1 % at half the Cu-Cu distance
  for the Cu 3s3p core) reaches into the neighbour spheres. The new opt-in key `!AUGMENT MATCHAE=T`
  matches to the all-electron waves: Cu ZV 11 goes from -4.07 % to +1.20/+0.83 % (VASP
  +0.97/+0.51), Fe ZV 8 from -3.9 % to +0.48/+0.59 % (VASP -0.55/-0.36). Au ZV 11 with MATCHAE
  gives -0.34/-0.23 % (promoted as `au_hbs_v2`, see Changes). The VARIATIONAL-mixer stall on these
  setups (and on Cs/Ba bcc) is fixed: its fallback step used the Kerker-filtered residual, which
  together with the unfiltered one-center part is not a descent direction. MATCHAE stays opt-in
  (re-benchmark of 2026-12-05, see Changes).
- **5d setups about 1 % too large (HBS, history; RESOLVED 2026-12-15: one f projector, see Changes).** Re Os Ir Pt Au Ta W (v1 and v2, every ZV tested) and Hf sit
  at +0.5 to +1.5 %, where VASP gives -0.5 to +0.4 % in the same protocol, so the setup error is
  about +1.1 %. The 4d metals (Mo, Ag, Pd) agree with VASP. Ruled out: the cutoff (120 Ry gives the
  same volumes as 80 Ry to 0.05 % for all 16 elements tested), the protocol (VASP), and the
  all-electron atom (5d/6s levels match NIST within 0.03 eV). Au fcc tests (2026-12-03): ZORA
  instead of scalar-relativistic gives +1.10 % (no change). A third d projector and LRHOX=6 change
  nothing. An NDLSS setup with the same radii and ZV gives +0.63 / +0.78 % (fcc/bcc, HBS +0.99 /
  +1.11 %). In scalar-relativistic mode both constructions zero the small components, so this gain
  is not from small components. Moving the second NDLSS partial waves from the bound box states
  (+0.11 H for d) to fixed energies near the valence level (new NDLSS `DEREF`, Bloechl-Foerst
  expansion) gives +0.63 % (DEREF 0.05) and +0.62 % (DEREF 0.2), total energies equal within
  0.1 meV: the augmentation is converged with respect to the partial-wave energies. The atom agrees
  with the VASP POTCAR levels (Au 5d -6.866 vs -6.878 eV, 6s -5.745 vs -5.760 eV, 4f/5s/5p within
  0.06 eV). The offset is specific to the open 5d shell: Cs and Ba agree with all-electron, Hg is
  +0.2 %, Tl/Pb/At about +0.5 %, Bi -0.6 %, Po 0. Open lead: the frozen-core treatment, since our
  setups with VASP's small valence are far off where VASP is not (Cu ZV 11 -4.1 % vs VASP +1.0 %,
  Au ZV 11 -6.9 % vs VASP 0 %). Resolved by MATCHAE (see the update above).
- The slow SCF start of the low-symmetry transition-metal oxides (all tested elements have XO and
  X2O since 2026-12-29).
- The heavy lanthanides (+2 to +3 %) are too large. Nd (-1.5 / -2.2 %) is close to VASP Nd (-1.0 / -1.4 %).
- VASP Gd (4f in the valence) gives no usable fit. (VASP Re_pv runs with the one-mesh decks
  of 2026-12-14.)
- Bi is 0.6 % below VASP (I resolved 2026-12-09, see Changes).
- Noble-gas oxides (hypothetical, barely bound) 1-4 % too small, see the 2026-12-11 entry.

### Results

| element | setup | ZV | dV fcc | dV bcc | nu fcc / bcc | grade | VASP POTCAR | VASP dV fcc / bcc | VASP nu fcc / bcc |
|---|---|---|---|---|---|---|---|---|---|
| Ac | `ac_hbs_sc_v2` | 11 | -0.18 % | -0.46 % | 0.24 / 0.46 | fair | Ac | +0.44 / -0.04 % | 8.02 / 0.91 |
| Ag | `ag_hbs_sc_v2` | 19 | +0.14 % | -1.27 % | 0.15 / 1.43 | poor | Ag | -0.08 / -1.50 % | 0.08 / 1.69 |
| Al | `al_hbs_sc_v1` | 11 | +0.40 % | +0.39 % | 0.41 / 0.39 | fair | - | - | - |
| Am | `am_hbs_sc_v1` | 17 | +0.27 % | +0.29 % | 0.28 / 0.29 | good | Am | -0.46 / -0.43 % | 0.50 / 0.49 |
| Ar | `ar_hbs_v1` | 8 | +0.46 % | +0.40 % | 0.47 / 0.40 | fair | Ar | +0.01 / +0.28 % | 0.10 / 0.29 |
| As | `as_hbs_sc_v3` | 15 | -0.01 % | -0.22 % | 0.07 / 0.32 | good | As | -0.65 / -0.29 % | 0.83 / 0.40 |
| At | `at_hbs_sc_v2` | 17 | -0.06 % | +0.06 % | 0.10 / 0.41 | fair | At | -0.67 / -0.47 % | 0.69 / 4.18 |
| Au | `au_hbs_v2` | 11 | -0.34 % | -0.58 % | 0.35 / 0.59 | fair | Au | -0.12 / -0.40 % | 0.14 / 0.41 |
| B | `b_ndlss_v0` | 3 | -0.11 % | -0.10 % | 0.11 / 0.16 | good | - | - | - |
| Ba | `ba_hbs_sc_v2` | 10 | -0.18 % | -0.13 % | 0.28 / 0.18 | good | - | - | - |
| Be | `be_hbs_sc_v1` | 4 | +0.06 % | +0.16 % | 0.09 / 0.16 | good | - | - | - |
| Bi | `bi_hbs_sc_v3` | 15 | -0.83 % | -0.62 % | 0.83 / 0.63 | fair | Bi_d | -0.40 / -0.30 % | 0.41 / 0.33 |
| Bk | `bk_hbs_sc_v1` | 19 | - | - | - | not tested | - | - | - |
| Br | `br_hbs_sc_v2` | 17 | -0.06 % | -0.04 % | 0.31 / 0.25 | good | Br | -0.44 / -0.61 % | 0.46 / 0.76 |
| C | `c_ndlss_v0` | 4 | +0.25 % | +0.00 % | 0.27 / 0.14 | good | - | - | - |
| Ca | `ca_hbs_sc_v2` | 10 | -0.00 % | -0.03 % | 0.02 / 0.06 | excellent | Ca_sv | +0.04 / +0.18 % | 0.31 / 0.24 |
| Cd | `cd_hbs_sc_v2` | 20 | -0.39 % | +0.21 % | 0.87 / 0.24 | fair | Cd | -0.13 / +0.53 % | 0.87 / 0.53 |
| Ce | `ce_hbs_sc_v2` | 12 | -0.34 % | -0.86 % | 0.41 / 0.92 | fair | Ce | -0.21 / -0.97 % | 0.37 / 1.07 |
| Cf | `cf_hbs_sc_v1` | 20 | - | - | - | not tested | - | - | - |
| Cl | `cl_ndlss_v0` | 7 | -0.26 % | -0.23 % | 0.27 / 0.24 | good | - | - | - |
| Cm | `cm_hbs_sc_v2` | 18 | -0.15 % | -0.05 % | 0.17 / 0.07 | good | Cm | -0.28 / -0.02 % | 0.49 / 0.15 |
| Co | `co_hbs_sc_v2` | 17 | +0.08 % | +0.21 % | 0.15 / 0.22 | good | Co | -0.35 / -0.48 % | 0.36 / 0.48 |
| Cr | `cr_hbs_sc_v2` | 14 | -0.08 % | +0.06 % | 0.09 / 0.07 | excellent | Cr_pv | -0.23 / -0.07 % | 0.23 / 0.08 |
| Cs | `cs_hbs_sc_v2` | 9 | +0.21 % | +0.13 % | 0.21 / 0.14 | good | - | - | - |
| Cu | `cu_hbs_sc_v2` | 19 | +0.53 % | +0.24 % | 0.72 / 0.26 | fair | Cu | +0.97 / +0.51 % | 1.16 / 0.52 |
| Dy | `dy_hbs_sc_v2` | 20 | -0.94 % | -1.39 % | 1.29 / 1.49 | poor | Dy | -12.86 / -10.81 % | 13.89 / 11.58 |
| Er | `er_hbs_sc_v2` | 22 | -0.54 % | -0.53 % | 0.60 / 0.53 | fair | Er | -11.32 / -9.31 % | 12.08 / 9.87 |
| Es | `es_hbs_sc_v1` | 21 | - | - | - | not tested | - | - | - |
| Eu | `eu_hbs_sc_v2` | 17 | +0.24 % | +0.40 % | 0.47 / 0.81 | fair | Eu | -0.82 / -1.76 % | 0.95 / 1.91 |
| F | `f_hbs_v1` | 7 | -0.62 % | -0.36 % | 0.65 / 0.41 | fair | - | - | - |
| Fe | `fe_hbs_sc_v2` | 16 | -0.13 % | +0.15 % | 0.19 / 0.16 | good | Fe | -0.55 / -0.36 % | 0.58 / 0.36 |
| Fm | `fm_hbs_sc_v1` | 22 | - | - | - | not tested | - | - | - |
| Fr | `fr_hbs_sc_v2` | 9 | +0.13 % | -0.15 % | 0.14 / 0.17 | good | - | - | - |
| Ga | `ga_hbs_sc_v2` | 21 | +0.05 % | +0.15 % | 0.64 / 0.15 | fair | Ga_d | +0.07 / +0.07 % | 0.56 / 0.12 |
| Gd | `gd_hbs_sc_v2` | 18 | +0.46 % | -1.51 % | 1.78 / 1.60 | poor | Gd | -11.77 / -12.76 % | 12.73 / 13.74 |
| Ge | `ge_hbs_sc_v2` | 22 | +1.26 % | +0.78 % | 2.55 / 0.78 | poor | Ge_d | +1.38 / +0.63 % | 2.60 / 0.66 |
| H | `h_ndlss_v0` | 1 | +0.54 % | +0.46 % | 0.55 / 0.47 | fair | - | - | - |
| Ha | `ha_hbs_sc_v1` | 27 | - | - | - | not tested | - | - | - |
| He | `he_hbs_v1` | 2 | +0.44 % | +0.50 % | 0.46 / 0.50 | fair | - | - | - |
| Hf | `hf_ndlss_sc_v2` | 26 | -0.13 % | -0.11 % | 0.14 / 0.18 | good | Hf_pv | -0.40 / -0.33 % | 0.40 / 0.35 |
| Hg | `hg_hbs_v3` | 34 | +0.28 % | +1.05 % | 0.93 / 1.40 | poor | Hg | +2.00 / +3.31 % | 2.29 / 3.32 |
| Ho | `ho_hbs_sc_v2` | 21 | -1.08 % | -0.44 % | 1.10 / 16.43 | poor | Ho | -13.07 / -10.81 % | 14.13 / 11.57 |
| I | `i_hbs_v2` | 7 | +0.36 % | -0.01 % | 0.37 / 0.09 | fair | I | -0.34 / -0.52 % | 0.38 / 0.60 |
| In | `in_hbs_sc_v2` | 21 | +0.13 % | +0.45 % | 0.31 / 0.46 | fair | In_d | +0.08 / +0.48 % | 0.35 / 0.48 |
| Ir | `ir_ndlss_sc_v2` | 31 | -0.09 % | -0.05 % | 0.13 / 0.07 | good | Ir | +0.15 / +0.07 % | 0.15 / 0.08 |
| K | `k_hbs_sc_v1` | 9 | -0.06 % | -0.01 % | 0.06 / 0.02 | excellent | - | - | - |
| Kr | `kr_hbs_v1` | 8 | +0.13 % | -0.03 % | 0.15 / 0.07 | good | Kr | +0.64 / +0.71 % | 0.64 / 0.75 |
| La | `la_hbs_sc_v2` | 11 | +0.17 % | -0.42 % | 0.22 / 0.42 | fair | La | +0.95 / +0.33 % | 1.29 / 2.86 |
| Li | `li_hbs_sc_v1` | 3 | +0.08 % | -0.06 % | 0.08 / 0.06 | excellent | Li_sv | -3.46 / +0.40 % | 4.52 / 1.94 |
| Lr | `lr_hbs_sc_v1` | 25 | - | - | - | not tested | - | - | - |
| Lu | `lu_hbs_sc_v2` | 25 | -0.18 % | -0.07 % | 0.19 / 0.08 | good | Lu | +0.20 / +0.33 % | 0.23 / 0.36 |
| Md | `md_hbs_sc_v1` | 23 | - | - | - | not tested | - | - | - |
| Mg | `mg_hbs_sc_v1` | 10 | +0.20 % | +0.05 % | 0.20 / 0.05 | good | - | - | - |
| Mn | `mn_hbs_sc_v2` | 15 | -0.05 % | +0.10 % | 0.09 / 0.11 | good | Mn_pv | -0.10 / -0.10 % | 0.11 / 0.12 |
| Mo | `mo_hbs_sc_v1` | 14 | +0.11 % | +0.19 % | 0.11 / 0.19 | good | Mo_sv | +0.12 / +0.21 % | 0.16 / 0.22 |
| N | `n_ndlss_v0` | 5 | -0.22 % | -0.10 % | 0.23 / 0.10 | good | - | - | - |
| Na | `na_hbs_sc_v1` | 9 | +0.00 % | +0.12 % | 0.00 / 0.12 | good | - | - | - |
| Nb | `nb_hbs_sc_v1` | 13 | +0.14 % | +0.20 % | 0.14 / 0.21 | good | - | - | - |
| Nd | `nd_hbs_sc_v2` | 14 | +0.52 % | +0.52 % | 0.52 / 0.54 | fair | Nd | -1.01 / -1.43 % | 1.15 / 1.58 |
| Ne | `ne_hbs_v1` | 8 | +0.06 % | +0.09 % | 0.15 / 0.10 | good | - | - | - |
| Ni | `ni_hbs_sc_v2` | 18 | +0.04 % | +0.25 % | 0.05 / 0.25 | good | Ni | -0.18 / -0.08 % | 0.19 / 0.19 |
| No | `no_ndlss_sc_v0` | 24 | - | - | - | not tested | - | - | - |
| Np | `np_hbs_sc_v2` | 15 | -0.13 % | -0.12 % | 0.13 / 0.17 | good | Np | -0.28 / -0.28 % | 0.29 / 0.35 |
| O | `o_ndlss_v0` | 6 | -0.46 % | -0.45 % | 0.48 / 0.46 | fair | - | - | - |
| Os | `os_ndlss_sc_v2` | 30 | -0.18 % | -0.09 % | 0.18 / 0.17 | good | Os | -0.09 / -0.02 % | 0.14 / 0.11 |
| P | `p_ndlss_v0` | 5 | +0.16 % | +0.04 % | 0.22 / 0.10 | good | - | - | - |
| Pa | `pa_hbs_sc_v1` | 13 | +0.22 % | +0.25 % | 0.32 / 0.30 | good | Pa | +0.11 / +0.13 % | 0.16 / 0.36 |
| Pb | `pb_hbs_sc_v2` | 36 | +0.41 % | +0.45 % | 0.42 / 0.73 | fair | Pb_d | -0.00 / -0.25 % | 0.08 / 0.87 |
| Pd | `pd_hbs_sc_v1` | 18 | +0.29 % | +0.30 % | 0.29 / 0.30 | good | Pd | -0.10 / -0.50 % | 0.10 / 0.52 |
| Pm | `pm_hbs_sc_v2` | 15 | +1.02 % | +1.14 % | 1.03 / 1.20 | poor | Pm | -2.77 / -2.64 % | 2.99 / 3.10 |
| Po | `po_hbs_sc_v2` | 16 | -0.13 % | +0.06 % | 0.16 / 0.10 | good | Po_d | -0.11 / +0.05 % | 0.11 / 0.06 |
| Pr | `pr_hbs_sc_v3` | 13 | +0.29 % | +0.68 % | 0.33 / 0.76 | fair | Pr | -1.21 / -2.15 % | 1.21 / 2.20 |
| Pt | `pt_ndlss_sc_v2` | 32 | -0.13 % | -0.05 % | 0.14 / 0.09 | good | Pt | -0.28 / -0.13 % | 0.28 / 0.13 |
| Pu | `pu_hbs_sc_v2` | 16 | -0.29 % | -0.34 % | 0.29 / 0.35 | fair | Pu | -0.32 / -0.41 % | 0.35 / 0.43 |
| Ra | `ra_hbs_sc_v1` | 10 | -0.48 % | +0.08 % | 0.53 / 0.44 | fair | - | - | - |
| Rb | `rb_hbs_sc_v1` | 9 | -0.13 % | -0.22 % | 0.14 / 0.23 | good | - | - | - |
| Re | `re_ndlss_sc_v2` | 29 | -0.14 % | -0.18 % | 0.15 / 0.20 | good | Re_pv | +0.44 / +0.54 % | 0.45 / 0.54 |
| Rf | `rf_hbs_sc_v1` | 26 | - | - | - | not tested | - | - | - |
| Rh | `rh_hbs_sc_v1` | 17 | +0.26 % | +0.21 % | 0.26 / 0.21 | good | - | - | - |
| Rn | `rn_hbs_v1` | 8 | -0.37 % | -0.01 % | 0.41 / 0.04 | fair | - | - | - |
| Ru | `ru_hbs_sc_v1` | 16 | +0.28 % | +0.29 % | 0.28 / 0.29 | good | - | - | - |
| S | `s_ndlss_v0` | 6 | +0.08 % | +0.39 % | 0.10 / 0.40 | fair | - | - | - |
| Sb | `sb_hbs_sc_v2` | 15 | +0.62 % | -0.07 % | 1.43 / 0.13 | poor | Sb | +0.60 / -0.08 % | 1.75 / 0.22 |
| Sc | `sc_hbs_sc_v2` | 11 | -0.11 % | -0.07 % | 0.10 / 0.07 | good | Sc_sv | -0.04 / -0.11 % | 0.14 / 0.14 |
| Se | `se_hbs_sc_v2` | 16 | +0.19 % | -0.41 % | 0.24 / 1.27 | poor | Se | +0.01 / -0.64 % | 0.13 / 1.38 |
| Si | `si_ndlss_v0` | 4 | -0.12 % | -0.37 % | 0.13 / 0.38 | fair | - | - | - |
| Sm | `sm_hbs_sc_v2` | 16 | -0.46 % | +1.39 % | 0.53 / 1.57 | poor | Sm | -4.71 / -6.40 % | 5.10 / 7.38 |
| Sn | `sn_hbs_sc_v2` | 22 | +0.95 % | +0.67 % | 1.33 / 0.67 | poor | Sn_d | +0.96 / +0.58 % | 2.19 / 0.59 |
| Sr | `sr_hbs_sc_v1` | 10 | -0.20 % | -0.32 % | 0.21 / 0.36 | fair | - | - | - |
| Ta | `ta_ndlss_sc_v2` | 27 | -0.17 % | -0.21 % | 0.24 / 0.24 | good | Ta_pv | -0.02 / -0.01 % | 0.05 / 0.06 |
| Tb | `tb_hbs_sc_v2` | 19 | -0.88 % | -1.12 % | 1.28 / 1.82 | poor | Tb | -12.28 / -11.28 % | 13.26 / 12.07 |
| Tc | `tc_hbs_sc_v1` | 15 | +0.20 % | +0.24 % | 0.20 / 0.24 | good | - | - | - |
| Te | `te_hbs_sc_v2` | 16 | -0.36 % | +0.42 % | 0.62 / 0.46 | fair | Te | -1.17 / -0.37 % | 1.51 / 0.37 |
| Th | `th_hbs_sc_v1` | 12 | +0.13 % | +0.37 % | 0.20 / 0.37 | fair | Th | -0.03 / +0.77 % | 0.23 / 1.74 |
| Ti | `ti_hbs_sc_v2` | 12 | -0.02 % | -0.07 % | 0.02 / 0.07 | excellent | Ti_sv | -0.27 / -0.37 % | 0.30 / 0.38 |
| Tl | `tl_hbs_sc_v2` | 35 | +0.25 % | +0.29 % | 0.27 / 0.38 | fair | Tl_d | -0.35 / -0.22 % | 0.37 / 0.32 |
| Tm | `tm_hbs_sc_v2` | 23 | -0.14 % | -0.11 % | 0.17 / 0.29 | good | Tm | -11.99 / -10.28 % | 12.83 / 10.96 |
| U | `u_hbs_sc_v1` | 14 | -0.18 % | -0.64 % | 0.35 / 0.67 | fair | U | -0.05 / -0.30 % | 0.10 / 0.31 |
| V | `v_hbs_sc_v1` | 13 | +0.01 % | -0.01 % | 0.01 / 0.02 | excellent | V_sv | +0.09 / +0.16 % | 0.09 / 0.17 |
| W | `w_ndlss_sc_v2` | 28 | -0.05 % | -0.31 % | 0.20 / 0.32 | good | W_sv | +0.15 / +0.06 % | 0.16 / 0.07 |
| Xe | `xe_hbs_v1` | 8 | -0.29 % | +0.30 % | 0.32 / 0.31 | good | Xe | +0.78 / +0.81 % | 0.79 / 0.81 |
| Y | `y_hbs_sc_v1` | 11 | -0.12 % | +0.05 % | 0.12 / 0.08 | good | - | - | - |
| Yb | `yb_hbs_sc_v1` | 24 | +0.84 % | +0.85 % | 0.85 / 0.88 | fair | Yb | +2.74 / +2.71 % | 9.05 / 11.27 |
| Zn | `zn_hbs_sc_v2` | 20 | +0.29 % | +0.25 % | 0.35 / 0.54 | fair | Zn | +0.45 / +0.45 % | 0.45 / 0.59 |
| Zr | `zr_hbs_sc_v1` | 12 | +0.11 % | -0.07 % | 0.12 / 0.09 | good | - | - | - |


## Atomic audit and first rebuild (2026-09-27, history)

Each `*.strc-species` file was built for an isolated atom (PBE, setup construction only) with the
setup diagnostics added on 2026-09-27. Status:

- **UNUSABLE** -- setup construction stops (mostly `OMAT NOT POSITIVE DEFINITE`: the PAW overlap
  operator is not positive definite, i.e. negative-norm states). Do not use.
- **GHOST** -- the atomic PAW Hamiltonian (diagonalized in a Bessel basis) has a bound state far
  below the valence level of that channel. Do not use.
- **INCOMPLETE** -- the local potential binds a state far below the valence level in a channel
  with a single projector. Atomic tests pass, but in solids the variational minimum can collapse
  into such states (NiO: 3-10 Ha below the physical state, growing with the cutoff). A second projector for that channel removed the collapse for Ni.
- **OK** -- no warning. (Not a validation of accuracy.)

**Rebuild (2026-09-27):** every flagged setup has a replacement `<el>_hbs_v1` /
`<el>_hbs_sc_v1` built from CP-PAW's HBS parameters (`parameters/stp.cntl`) with two
projectors per s/p/d channel. All 63 replacements build cleanly (re-audited). Ten needed
a different variant than the original (standard <-> semicore; see each file's header), and
U needed its matching radii scaled by 1.1. The replacements are checked for the isolated
atom only; solid-state validation (lattice constants, cutoff convergence) is listed under
"Validated in solids" below as it is done. Use the replacement, not the flagged setup.

### First solid-state checks (2026-09-28)

PBE equilibrium lattice constants (2026-09-28): 5 points at +-3 %, cubic
E(V) fit, 12x12x12 k-points, Mermin 500 K, DAV+VARIATIONAL. Reference: AE PBE
(Delta-benchmark volumes).

| setup | solid | cutoff | a0 [AA] | AE PBE [AA] | error |
|---|---|---|---|---|---|
| `fe_hbs_v1` (FM) | bcc Fe | 45 Ry | 2.791 | 2.832 | -1.5 % |
| `cu_hbs_v1` | fcc Cu | 45 Ry | 3.594 | 3.632 | -1.0 % |
| `cu_hbs_v1` | fcc Cu | 70 Ry | 3.593 | 3.632 | -1.1 % |
| `cu_hbs_v1`, NPRO=3 3 3 | fcc Cu | 70 Ry | 3.591 | 3.632 | -1.1 % |
| `cu_ndlss_v0` (old) | fcc Cu | 70 Ry | 3.666 | 3.632 | +0.9 % |
| `mo_hbs_sc_v1` (4s4p valence) | bcc Mo | 70 Ry | 3.172 | 3.163 | +0.3 % |
| control: `SI_NDLSS_V0` (regression) | diamond Si | 40 Ry | 5.490 | 5.469 | +0.4 % |

Conclusions:
- The code is fine (Si, Mo within normal PAW accuracy).
- The frozen-semicore 3d setups (Fe, Cu with ZV=8/11) are about 1 % off, and
  the error depends on the construction (old NDLSS +0.9 %, HBS -1.1 %), not
  on cutoff or projector count. **Do not use them for lattice constants,
  phonons or elastic properties.** They are fine for electronic structure
  (no ghosts, no collapse).
- The semicore setup of Mo is accurate.

Semicore 3d setups (2026-09-28, after the construction fix 9672667; all ten
3d `*_HBS_SC` parameter sets now build without ghost/incompleteness
warnings):

| setup | RCL/RCOV | suggested cutoff | a0 [AA] | error |
|---|---|---|---|---|
| CU_HBS_SC (stock) | 0.5 | 137 Ry | 3.649 (110 Ry) | +0.46 % |
| CU_HBS_SC, radii 0.8 | 0.8 | 43 Ry | 3.697 (45/60 Ry) | +1.8 % |

The error grows with the augmentation radius (frozen-core HBS 0.75: -1.1 %,
old NDLSS 0.7: +0.9 %, semicore 0.8: +1.8 %, semicore 0.5: +0.46 %). VASP's
Cu_pv reaches ~0.2 % with a larger radius at 27 Ry, so the construction,
not PAW itself, is too sensitive to the radius. OPEN: sweep RCL, the local
potential radius and the core pseudization radius separately to find the
term that drives the error. Until then: CU_HBS_SC stock for structural
accuracy (expensive), `cu_hbs_v1` for electronic structure.

Summary: 42 OK, 16 incomplete, 5 ghost, 42 unusable (of 105).

| setup | status | detail | replacement (2026-09-27 rebuild) |
|---|---|---|---|
| `ba_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `ba_hbs_sc_v1` (BA_HBS_SC, NPRO=2 2 2 1) |
| `bi_ndlss_sc_v0` | UNUSABLE | inaccuracy while unscreening ps potential | `bi_hbs_v1` (BI_HBS, NPRO=2 2 2 1) |
| `bk_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `bk_hbs_sc_v1` (BK_HBS_SC, NPRO=2 2 2 1) |
| `ce_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `ce_hbs_sc_v1` (CE_HBS_SC, NPRO=2 2 2 1) |
| `cf_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `cf_hbs_sc_v1` (CF_HBS_SC, NPRO=2 2 2 1) |
| `cs_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `cs_hbs_sc_v1` (CS_HBS_SC, NPRO=2 2 2) |
| `dy_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `dy_hbs_sc_v1` (DY_HBS_SC, NPRO=2 2 2 1) |
| `er_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `er_hbs_sc_v1` (ER_HBS_SC, NPRO=2 2 2 1) |
| `es_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `es_hbs_sc_v1` (ES_HBS_SC, NPRO=2 2 2 1) |
| `eu_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `eu_hbs_sc_v1` (EU_HBS_SC, NPRO=2 2 2 1) |
| `f_ndlss_v0` | UNUSABLE | omat not positive definite | `f_hbs_v1` (F_HBS, NPRO=2 2 2) |
| `fm_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `fm_hbs_sc_v1` (FM_HBS_SC, NPRO=2 2 2 1) |
| `gd_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `gd_hbs_sc_v1` (GD_HBS_SC, NPRO=2 2 2 1) |
| `hf_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `hf_hbs_sc_v1` (HF_HBS_SC, NPRO=2 2 2 1) |
| `ho_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `ho_hbs_sc_v1` (HO_HBS_SC, NPRO=2 2 2 1) |
| `lr_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `lr_hbs_sc_v1` (LR_HBS_SC, NPRO=2 2 2 1) |
| `lu_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `lu_hbs_sc_v1` (LU_HBS_SC, NPRO=2 2 2 1) |
| `md_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `md_hbs_sc_v1` (MD_HBS_SC, NPRO=2 2 2 1) |
| `mo_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `mo_hbs_sc_v1` (MO_HBS_SC, NPRO=2 2 2) |
| `na_ndlss_sc_v0` | UNUSABLE | inaccuracy while unscreening ps potential | `na_hbs_sc_v1` (NA_HBS_SC, NPRO=2 2 2) |
| `nb_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `nb_hbs_sc_v1` (NB_HBS_SC, NPRO=2 2 2) |
| `nd_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `nd_hbs_sc_v1` (ND_HBS_SC, NPRO=2 2 2 1) |
| `np_ndlss_v0` | UNUSABLE | omat not positive definite | `np_hbs_sc_v1` (NP_HBS_SC, NPRO=2 2 2 1) |
| `os_ndlss_v0` | UNUSABLE | omat not positive definite | `os_hbs_v1` (OS_HBS, NPRO=2 2 2 1) |
| `pa_ndlss_v0` | UNUSABLE | omat not positive definite | `pa_hbs_sc_v1` (PA_HBS_SC, NPRO=2 2 2 1) |
| `pm_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `pm_hbs_sc_v1` (PM_HBS_SC, NPRO=2 2 2 1) |
| `po_ndlss_sc_v0` | UNUSABLE | bisection loop not converged | `po_hbs_v1` (PO_HBS, NPRO=2 2 2 1) |
| `pr_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `pr_hbs_sc_v1` (PR_HBS_SC, NPRO=2 2 2 1) |
| `pu_ndlss_v0` | UNUSABLE | omat not positive definite | `pu_hbs_sc_v1` (PU_HBS_SC, NPRO=2 2 2 1) |
| `ra_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `ra_hbs_sc_v1` (RA_HBS_SC, NPRO=2 2 2 1) |
| `re_ndlss_v0` | UNUSABLE | omat not positive definite | `re_hbs_v1` (RE_HBS, NPRO=2 2 2 1) |
| `rf_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `rf_hbs_sc_v1` (RF_HBS_SC, NPRO=2 2 2 1) |
| `rh_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `rh_hbs_sc_v1` (RH_HBS_SC, NPRO=2 2 2) |
| `ru_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `ru_hbs_sc_v1` (RU_HBS_SC, NPRO=2 2 2) |
| `sm_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `sm_hbs_sc_v1` (SM_HBS_SC, NPRO=2 2 2 1) |
| `tb_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `tb_hbs_sc_v1` (TB_HBS_SC, NPRO=2 2 2 1) |
| `tc_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `tc_hbs_sc_v1` (TC_HBS_SC, NPRO=2 2 2) |
| `th_ndlss_v0` | UNUSABLE | omat not positive definite | `th_hbs_sc_v1` (TH_HBS_SC, NPRO=2 2 2 1) |
| `tm_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `tm_hbs_sc_v1` (TM_HBS_SC, NPRO=2 2 2 1) |
| `v_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `v_hbs_sc_v1` (V_HBS_SC, NPRO=2 2 2) |
| `y_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `y_hbs_sc_v1` (Y_HBS_SC, NPRO=2 2 2) |
| `zr_ndlss_sc_v0` | UNUSABLE | omat not positive definite | `zr_hbs_sc_v1` (ZR_HBS_SC, NPRO=2 2 2) |
| `ac_ndlss_v0` | GHOST | ghost in l=0 at -1.1737 H (valence -0.1405 H) | `ac_hbs_sc_v1` (AC_HBS_SC, NPRO=2 2 1 1) |
| `cm_ndlss_sc_v0` | GHOST | ghost in l=0 at -0.5589 H (valence -0.1654 H) | `cm_hbs_sc_v1` (CM_HBS_SC, NPRO=2 2 2 1) |
| `ha_ndlss_sc_v0` | GHOST | ghost in l=0 at -0.7788 H (valence -0.2362 H) | `ha_hbs_sc_v1` (HA_HBS_SC, NPRO=2 2 2 1) |
| `la_ndlss_v0` | GHOST | ghost in l=0 at -0.4886 H (valence -0.1310 H) | `la_hbs_sc_v1` (LA_HBS_SC, NPRO=2 2 2 1) |
| `u_ndlss_v0` | GHOST | ghost in l=0 at -2.4643 H (valence -0.1536 H) | `u_hbs_sc_v1` (U_HBS_SC RCLx1.1, NPRO=2 2 2 1) |
| `ag_ndlss_v0` | INCOMPLETE | l=0: local-potential state -0.9571 H vs valence -0.1675 H | `ag_hbs_v1` (AG_HBS, NPRO=2 2 2) |
| `as_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.1187 H vs valence -0.5370 H | `as_hbs_v1` (AS_HBS, NPRO=2 2 2) |
| `at_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.3444 H vs valence -0.7152 H | `at_hbs_v1` (AT_HBS, NPRO=2 2 2 1) |
| `au_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.2174 H vs valence -0.2173 H | `au_hbs_v1` (AU_HBS, NPRO=2 2 2 1) |
| `br_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.4133 H vs valence -0.7449 H | `br_hbs_v1` (BR_HBS, NPRO=2 2 2) |
| `co_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.0110 H vs valence -0.2056 H | `co_hbs_v1` (CO_HBS, NPRO=2 2 2) |
| `cu_ndlss_v0` | INCOMPLETE | l=0: local-potential state -0.7858 H vs valence -0.1750 H | `cu_hbs_v1` (CU_HBS, NPRO=2 2 2) |
| `fe_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.0422 H vs valence -0.1986 H | `fe_hbs_v1` (FE_HBS, NPRO=2 2 2) |
| `hg_ndlss_v0` | INCOMPLETE | l=0: local-potential state -0.8877 H vs valence -0.2558 H | `hg_hbs_v1` (HG_HBS, NPRO=2 2 2 1) |
| `i_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.4231 H vs valence -0.6442 H | `i_hbs_v1` (I_HBS, NPRO=2 2 2) |
| `ir_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.6099 H vs valence -0.2372 H | `ir_hbs_v1` (IR_HBS, NPRO=2 2 2 1) |
| `ni_ndlss_v0` | INCOMPLETE | l=0: local-potential state -0.9812 H vs valence -0.2123 H | `ni_hbs_v1` (NI_HBS, NPRO=2 2 2) |
| `pt_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.3871 H vs valence -0.2133 H | `pt_hbs_sc_v1` (PT_HBS_SC, NPRO=2 2 2 1) |
| `sb_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.1410 H vs valence -0.4752 H | `sb_hbs_v1` (SB_HBS, NPRO=2 2 2) |
| `se_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.2917 H vs valence -0.6401 H | `se_hbs_v1` (SE_HBS, NPRO=2 2 2) |
| `te_ndlss_v0` | INCOMPLETE | l=0: local-potential state -1.2914 H vs valence -0.5594 H | `te_hbs_v1` (TE_HBS, NPRO=2 2 2) |
| `al_ndlss_v0` | OK |  |  |
| `am_ndlss_sc_v0` | OK |  |  |
| `ar_ndlss_v0` | OK |  |  |
| `b_ndlss_v0` | OK |  |  |
| `be_ndlss_v0` | OK |  |  |
| `c_ndlss_v0` | OK |  |  |
| `ca_ndlss_sc_v0` | OK |  |  |
| `cd_ndlss_v0` | OK |  |  |
| `cl_ndlss_v0` | OK |  |  |
| `cr_ndlss_sc_v0` | OK |  |  |
| `fr_ndlss_sc_v0` | OK |  |  |
| `ga_ndlss_sc_v0` | OK |  |  |
| `ge_ndlss_sc_v0` | OK |  |  |
| `h_ndlss_v0` | OK |  |  |
| `he_ndlss_v0` | OK |  |  |
| `in_ndlss_sc_v0` | OK |  |  |
| `k_ndlss_sc_v0` | OK |  |  |
| `kr_ndlss_v0` | OK |  |  |
| `li_ndlss_v0` | OK |  |  |
| `mg_ndlss_v0` | OK |  |  |
| `mn_ndlss_sc_v0` | OK |  |  |
| `n_ndlss_v0` | OK |  |  |
| `ne_ndlss_v0` | OK |  |  |
| `no_ndlss_sc_v0` | OK |  |  |
| `o_ndlss_v0` | OK |  |  |
| `p_ndlss_v0` | OK |  |  |
| `pb_ndlss_sc_v0` | OK |  |  |
| `pd_ndlss_v0` | OK |  |  |
| `rb_ndlss_sc_v0` | OK |  |  |
| `rn_ndlss_v0` | OK |  |  |
| `s_ndlss_v0` | OK |  |  |
| `sc_ndlss_sc_v0` | OK |  |  |
| `si_ndlss_v0` | OK |  |  |
| `sn_ndlss_sc_v0` | OK |  |  |
| `sr_ndlss_sc_v0` | OK |  |  |
| `ta_ndlss_sc_v0` | OK |  |  |
| `ti_ndlss_sc_v0` | OK |  |  |
| `tl_ndlss_sc_v0` | OK |  |  |
| `w_ndlss_sc_v0` | OK |  |  |
| `xe_ndlss_v0` | OK |  |  |
| `yb_ndlss_sc_v0` | OK |  |  |
| `zn_ndlss_v0` | OK |  |  |
