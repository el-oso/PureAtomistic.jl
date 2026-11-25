# ωB97X-D dispersion term (not computed by PureXC)

This file records what the "-D" of ωB97X-D is, so that a caller can add it. PureXC holds the
exchange-correlation part only (`hyb/hyb_gga_xc_wb97x_d.md`); Libxc does not include this term
either (its `hyb_gga_xc_wb97x_d` reports no dispersion or nonlocal-correlation parameters).
The term depends on nuclear positions, not on the density, so it is neither a density
functional nor evaluated on the XC grid.

## 1. Identifier

- Damped atom–atom C₆ dispersion of [CHG08a], used with ωB97X-D only (Q-Chem calls it
  "DFT-CHG", [QC]). No Libxc identifier. Not Grimme's D2 as published (different damping and
  no global scaling), and not D3: ωB97X-D3 (Lin, Li, Mao, Chai, arXiv:1211.0387v1, read in
  part; its journal version was not checked) is a different, reoptimized functional with
  DFT-D3 dispersion and its own parameters.

## 2. References

- [CHG08a] J.-D. Chai, M. Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615 (2008),
  doi:10.1039/B810189B. Read. Sec. 2, Eqs. (1)–(3); Table 1 (a = 6.0); Fig. 1.
- [G06] S. Grimme, J. Comput. Chem. 27, 1787 (2006), doi:10.1002/jcc.20495 ([CHG08a] ref. 37
  in the published version, ref. 34 in the preprint), source of the atomic C₆ coefficients and
  van der Waals radii. **Not read**: no free copy could be downloaded (the copy found requires a
  login). Its tables and combination rules are taken from the secondary sources below.
- [TM] TURBOMOLE documentation, section "Empirical Dispersion Correction for DFT
  Calculations" (https://extras.csc.fi/chem/progs/turbomole/DOC/DOC_HTML/node153.html). Read
  in full. It describes Grimme's DFT-D with "the parameters of the second DFT-D publication"
  (its ref. 73, which is [G06]): Eqs. (6.10)–(6.13), Table 6.3 (atomic C₆ and R₀ for H–Xe),
  Table 6.4 (the older H–Ne parameters, not used here).
- [VASP] VASP wiki, page "DFT-D2" (https://www.vasp.at/wiki/index.php/DFT-D2). Read. States the
  units of the inputs VDW_C6 (J nm⁶ mol⁻¹) and VDW_R0 (Å), C₆^{ij} = √(C₆^{ii} C₆^{jj}) and
  R₀^{ij} = R₀^i + R₀^j, and a radius scale s_R "usually fixed at 1.00". It gives no table.
- [QC] Q-Chem 6.4 manual, section "DFT-D" (https://manual.q-chem.com/6.4/subsec_DFT-D.html).
  Read (the DFT-D2 and DFT-CHG parts). Eqs. (5.23)–(5.26); "DFT-CHG is only defined for
  elements up to Xe"; "The ωB97X-D and ωM05-D functionals automatically employ the DFT-CHG
  dispersion correction when used via METHOD = wB97X-D"; the damping parameter a defaults to
  600/100 = 6.0 (keyword DFT_D_A).

Status used below: "checked against secondary sources" means stated in [TM], [VASP] or [QC]
(as given per item) and not read in [G06] itself.

## 3. Variables and units

Hartree atomic units, so that (D2) gives E_disp in hartree:

| symbol | meaning | unit |
|---|---|---|
| R_ij = \|R_i − R_j\| | distance between nuclei i and j | bohr |
| C₆^i | atomic dispersion coefficient of the element of atom i (table of section 5) | hartree·bohr⁶ |
| C₆^{ij} | pair dispersion coefficient, (D4) | hartree·bohr⁶ |
| R₀^i | atomic van der Waals radius of the element of atom i (table of section 5) | bohr |
| R_r | sum of the vdW radii of atoms i and j, (D4) | bohr |
| a | damping parameter | — |

The table of section 5 gives C₆^i in J nm⁶ mol⁻¹ and R₀^i in Å (checked against secondary
sources: [TM] Table 6.3 heading, [VASP] input units). Conversions, computed from CODATA 2018
(E_h = 4.3597447222071e-18 J, N_A = 6.02214076e23 mol⁻¹, a₀ = 0.529177210903e-10 m):
1 J nm⁶ mol⁻¹ = 17.345276977465456 hartree·bohr⁶ and 1 Å = 1.8897261246257702 bohr.

## 4. Equations

(D1) Total energy, [CHG08a] Eq. (1): E_DFT-D = E_KS-DFT + E_disp, with E_KS-DFT computed with
ωB97X-D's XC functional (whose parameters were fitted together with this term,
self-consistently, [CHG08a] text before Table 1, so neither part is meant to be used
without the other).

(D2) [CHG08a] Eq. (2), "unscaled":

    E_disp = − Σ_{i=1}^{N_at−1} Σ_{j=i+1}^{N_at} C₆^{ij} / R_ij⁶ · f_damp(R_ij)

with N_at the number of atoms, C₆^{ij} the dispersion coefficient of the atom pair and R_ij
the interatomic distance. There is no global scale factor (Grimme's s₆ is 1: "constraining for
the correct asymptotic pairwise vdW potentials (i.e. no overall scaling)"). [QC] Eq. (5.23)
has the same double sum with s₆; [QC] sets s₆ = 1 for functionals other than PBE, BLYP, BP86
and B3LYP.

(D3) Damping, [CHG08a] Eq. (3) ([QC] Eq. (5.26) is the same):

    f_damp(R) = 1 / (1 + a (R / R_r)^{−12})

with R_r "the sum of vdW radii of the atomic pair ij" and a the one nonlinear parameter.
f_damp → 1 at large R; as R → 0, f_damp ≈ (R/R_r)^{12}/a, so C₆ f_damp/R⁶ → 0 and E_disp stays
finite (the point of [CHG08a] Fig. 1).

Limits and the form to evaluate (derived from (D2)–(D3)). With t = (R/R_r)^{12},
f_damp = t/(t + a) and 1 − f_damp = a/(t + a). One pair contributes E_pair = −C₆ f_damp / R⁶
to E_disp, with

    C₆ f_damp / R⁶ = C₆ R⁶ / (R_r^{12} (t + a)),

which is finite for every R ≥ 0 and exactly zero at R = 0: coincident atoms contribute
nothing, and no R^{−12} or R^{−6} is formed. The pair's derivative with respect to its
distance, from f_damp′(R) = 12 f_damp (1 − f_damp)/R:

    dE_pair/dR = (C₆ f_damp / R⁷) (12 f_damp − 6)
               = C₆ R⁵ (12 f_damp − 6) / (R_r^{12} (t + a)),

and the nuclear gradient is ∂E_disp/∂R_i = Σ_{j≠i} (dE_pair/dR)(R_ij) (R_i − R_j)/R_ij, whose
term tends to zero as R_ij → 0 (dE_pair/dR is O(R⁵) there). Forming f_damp′ by differentiating
t/(t + a) with the quotient rule cancels when t ≫ a (large R); 12 f_damp (1 − f_damp)/R with
1 − f_damp = a/(t + a) does not. These follow from the equations (dE_pair/dR was checked
against a central difference at three distances); they are not stated in [CHG08a].

(D4) Atomic data and combination rules. [CHG08a]: "except for using our new damping function
and constraining for the correct asymptotic pairwise vdW potentials … we follow Grimme's work",
that is the atomic C₆ and radii of [G06]. Checked against secondary sources:

    C₆^{ij} = √(C₆^i C₆^j)        ([TM] Eq. (6.11); [VASP]; [QC] Eq. (5.25))
    R_r     = R₀^i + R₀^j         ([TM] text after Eq. (6.13): "the sum of atomic vdW radii";
                                    [VASP] R₀^{ij} = R₀^i + R₀^j; [QC] after Eq. (5.24))

with C₆^i and R₀^i the tabulated values of section 5, used as tabulated: **no further radius
scaling**. [TM] states that the general scaling factor of the radii was decreased from 1.22
(Grimme's first paper) to 1.10 "in the second implementation" and that the radii "used" are
those of its Table 6.3. That the 1.10 is already contained in the tabulated R₀ follows from the
numbers: R₀/1.10 for H, C, N, O, F, Ne is 0.9100, 1.3200, 1.2700, 1.2200, 1.1700, 1.1300 Å, and
the older radii of [TM] Table 6.4 divided by 1.22 are the same to 0.002 Å (0.9098, 1.3197,
1.2705, 1.2213, 1.1721, 1.1311), so both tables are one set of unscaled radii times their scale
factor (computed for this spec). [VASP]'s s_R = 1.00 with these R₀ is the same statement. The
first paper's harmonic-mean rule C₆^{ij} = 2C₆^i C₆^j/(C₆^i + C₆^j) ([TM] Eq. (6.12)) is not
used.

That Q-Chem's DFT-CHG uses exactly these C₆ and R₀: [QC] uses the symbol R₀,AB ("the sum of the
van der Waals radii for atoms A and B") in both Eq. (5.24) (D2) and Eq. (5.26) (CHG), states
that its D2 parameters "default to the values optimized by Grimme", and defines DFT-CHG only up
to Xe, the range of the [G06] table. It does not list the DFT-CHG values separately; **not
checked** beyond this.

## 5. Constants

| constant | value | source | status |
|---|---|---|---|
| a | 6.0 | [CHG08a] Table 1; [QC] default DFT_D_A = 600 (a = 6.00) | paper |
| global scale s₆ | 1 (none) | [CHG08a] Sec. 2 | paper |
| C₆^i, R₀^i | table below | [G06] via [TM] Table 6.3 | checked against secondary sources |

Atomic C₆ (J nm⁶ mol⁻¹) and van der Waals radii R₀ (Å), H–Xe, as printed in [TM] Table 6.3
(its notes: C₆ "derived from UDFT-PBE0/QZVP computations", R₀ "derived from atomic ROHF/TZV
computations"; values marked † are "average of preceding group VIII and following group III
element", ‡ "average of preceding group II and following group III element"):

| element | C₆ | R₀ | element | C₆ | R₀ |
|---|---|---|---|---|---|
| H | 0.14 | 1.001 | K | 10.80 † | 1.485 |
| He | 0.08 | 1.012 | Ca | 10.80 † | 1.474 |
| Li | 1.61 | 0.825 | Sc–Zn (each) | 10.80 † | 1.562 ‡ |
| Be | 1.61 | 1.408 | Ga | 16.99 | 1.650 |
| B | 3.13 | 1.485 | Ge | 17.10 | 1.727 |
| C | 1.75 | 1.452 | As | 16.37 | 1.760 |
| N | 1.23 | 1.397 | Se | 12.64 | 1.771 |
| O | 0.70 | 1.342 | Br | 12.47 | 1.749 |
| F | 0.75 | 1.287 | Kr | 12.01 | 1.727 |
| Ne | 0.63 | 1.243 | Rb | 24.67 † | 1.628 |
| Na | 5.71 † | 1.144 | Sr | 24.67 † | 1.606 |
| Mg | 5.71 † | 1.364 | Y–Cd (each) | 24.67 † | 1.639 ‡ |
| Al | 10.79 | 1.639 | In | 37.32 | 1.672 |
| Si | 9.23 | 1.716 | Sn | 38.71 | 1.804 |
| P | 7.84 | 1.705 | Sb | 38.44 | 1.881 |
| S | 5.57 | 1.683 | Te | 31.74 | 1.892 |
| Cl | 5.07 | 1.639 | I | 31.50 | 1.892 |
| Ar | 4.61 | 1.595 | Xe | 29.99 | 1.881 |

Sc–Zn are the ten elements Sc, Ti, V, Cr, Mn, Fe, Co, Ni, Cu, Zn and Y–Cd the ten elements Y,
Zr, Nb, Mo, Tc, Ru, Rh, Pd, Ag, Cd, each with the row's values. Convert with the factors of
section 3 (C₆ × 17.345276977465456 to hartree·bohr⁶, R₀ × 1.8897261246257702 to bohr). The
table was transcribed from [TM] and compared with it number by number; no entry was compared
with [G06] itself.

## 6. Domain

- An atom whose element is not in the table (beyond Xe, or a ghost or point charge without an
  element) is a caller error: the term is not defined for it, and the caller gets an error
  naming the element. Taking C₆ = 0 for it, which [TM] does silently ("the calculation
  proceeds with an atomic C₆ parameter of 0.0"), drops part of the dispersion energy without
  notice and is not done. [QC]: "DFT-CHG is only defined for elements up to Xe."
- R_ij ≥ 0; R_ij = 0 is allowed and contributes zero (section 4). Nuclear coordinates that are
  NaN or Inf are a caller error.

## 7. What PureXC reports

Nothing about this term is part of PureXC's functional values or outputs. A caller using
ωB97X-D adds E_disp (and its nuclear gradient) itself. Note for the quantum_engine program
(see `hyb/hyb_gga_xc_wb97x_d.md`, section 8): its "b97x-d" method sends dispersion to
D3(BJ), which is not (D2)–(D4).
