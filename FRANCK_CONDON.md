# Franck–Condon ensembles in option 10

Install this branch of nemophoto in both the calculation and NemoView environments.
Run `Nemo` (or the installed `nemo` entry point), select **10**, and supply a
frequency file and a NEMO Q-Chem single-point output for each available minimum.
Leave a frequency prompt empty to skip that state. Supply at least two states.
Use the same SP model, charge, atom order and isotopes throughout. Check state
character at both minima. Labels refer to the first vacuum root of each spin.
The program rejects mismatched SP geometries, including accidentally sampled geometries.

| Minima | Channels with quantum vibrations |
|---|---|
| S0 and S1 | Absorption, fluorescence and optional S1 to S0 internal conversion |
| S0 and T1 | Phosphorescence and T1 to S0 ISC |
| S1 and T1 | Direct ISC and reverse ISC |

With all three pairs, upload `FC_S0_.lx`, `FC_S1_.lx` and `FC_T1_.lx`
to NemoView and assign the same molecule name. Each initial state's file
can also be used alone. Higher electronic roots and unpaired channels retain
the existing single-geometry approximation. Do not interpret their sum as a
fully vibronic total. A changed initial root under solvent reordering
requires an identity check and the code stops in that case.

## Choosing a torsion treatment

For a new four-job TDA calculation with flexible substituents, select **coupled**
at the option 10 model prompt. Use **ht** for the earlier harmonic FC+HT
calculation and **methyl** for a sensitivity check. Blank still selects
the original zp calculation without HT. Use a different prefix for each run.

```python
from nemo import fc, analysis

# Omit T1 if only singlet absorption, emission and IC are needed.
inputs = {s: (f"{s}/freq.log", f"{s}/ht.out") for s in ("S0", "S1", "T1")}
paths = fc.build(inputs, temperature=298, width=.015, dt=.10, correction="both",
                 model="zp", ht=True, rotors="coupled", prefix="coupled")
table = analysis.Ensemble(paths["S1"]).rate((2.77, 1.59))
for vacuum_pair, label in table.attrs["fc_transitions"].items():
    print(vacuum_pair, label, table.set_index("Transition").at[label, "Rate(s^-1)"])
```

The table displays the solvent rank. For example, the vacuum S1 to T1 pair
may appear as S1~>T2. Only entries in this mapping have stored vibrational
traces. Other rows can still use the one-geometry estimate. The mapping
follows the existing energy ordering and does not establish that the same
electronic character was followed between minima. Inspect root character
and conformers before combining calculations.

Both rotor options use the same SP relaxation constraints and the same
electronic inputs as ht. The API also supports FC without HT. The default
`rotors="harmonic"` preserves previous calls. Cartesian calculations require
harmonic treatment. No change to the LX reader or file version is required.

* **Coupled** uses nonterminal, acyclic heavy-atom bonds from the sampling
  code. For each axis, the angular Jacobian A averages the corresponding
  dihedrals. For a mass-weighted Hessian H the relaxed stiffness is the
  reciprocal diagonal of A H⁻¹ Aᵀ. The effective inertia is the squared norm
  of the corresponding column of the pseudoinverse of A. A periodic potential
  κ(1 − cos(nθ))/n² has the local relaxed stiffness κ, with n = 3 for CH₃
  and 1 otherwise. Fit H + Aᵀ diag(d) A to the thermally occupied rotor
  variances folded into one well. The update preserves all cross terms with
  the remaining vibrations. Rediagonalize before projecting the electronic
  derivatives. This is a temperature-dependent harmonic approximation.
* **Methyl** solves independent threefold CH₃ rotors on a periodic grid,
  retaining their angular and momentum matrix elements and interference
  with the harmonic bath. It discards methyl–bath Hessian coupling.
  The rotor potential at the displaced angle consumes part of each SP
  relaxation budget. Rotor zero-point differences enter the time trace,
  so the stored e00 offset includes only the bath zero-point correction.
  With no selected methyl bonds this recovers the harmonic calculation.

The bond selection is topological and can include stiff or conjugated bonds.
Ring puckering and collective conformer switching are outside the model.
Local curvature alone cannot determine a real barrier profile. Inspect
curvature warnings, check weak rates against the energy gap and linewidth,
and rebuild at each temperature. Neither treatment requires a fitted
torsional cutoff or additional electronic calculations.

## Choosing the transformation

Option 10 and `fc.build` default to `model="zp"`. This experimental model uses
the zero-point variance only to choose the rotation. The FC trace still uses
the requested temperature. Select `cartesian` for the previous Cartesian polar
transformation without SP fitting. To reproduce the previous grid set
`dt=0.15` explicitly.

For each pair A, B, the internal coordinates are all bond lengths in angstroms,
bond angles and proper dihedrals in radians. Torsional differences wrap at
±π. Let W be the derivative of these coordinates with respect to mass-weighted
normal coordinates. The initial map is J = pinv(W_B) W_A. An orthogonal R
minimizes the expected harmonic energy of the forward and reverse mapping
errors with zero-point fluctuations. For vibrational quanta h_i and g_j in eV,
the objective sums the following over all mode pairs, without frequency blocks.

```text
g_j²/(4 h_i) (R_ji - J_ji)² + h_i²/(4 g_j) (R_ji - (J⁻¹)_ij)²
```

A single shift K gives Q_B = R Q_A + K and the reciprocal shift −RᵀK.
The fit uses the SP energies E_A(B) − E_A(A) and E_B(A) − E_B(B), excluding
ZPE and dielectric shifts. It minimizes changes to the internal-coordinate
displacements in harmonic energy coordinates subject to both constraints.
Check that each SP includes both relevant roots. Incompatible relaxation
energies, changed connectivity, linear angles or a deficient map can prevent
a fit. Review the inputs before deliberately choosing the Cartesian model.

The files record the model, both directional relaxations (`lambda_initial`
and `lambda_final`), the rotation objective (`mapping_cost_eV`) and the mean
thermal change in potential energy due to curvature (`curvature_eV`).
A warning flags curvature larger in magnitude than the final relaxation.
This is a diagnostic only. Exact SP fits at the minima do not guarantee
accurate off-minimum gaps, especially for floppy molecules. For 6b conformer 2,
the 298 K T1 to S1 curvature contribution is about 1.18 eV, much larger than
the 0.354 eV final relaxation. Treat its reverse ISC as a model sensitivity test.

## Frequency inputs

Prefer Gaussian 16 `.fchk` with Cartesian force constants and real atomic
weights. Use `formchk input.chk output.fchk` or supply `.chk` when Gaussian's
`formchk` is on PATH. The reader diagonalizes the mass-weighted Hessian after
projecting out translations and rotations. For Gaussian logs the reader first looks for
a complete frequency archive with Cartesian force constants. It uses the
matching archive coordinates and checks the frequencies against the printed
values. Otherwise it uses the displacement table, preferring HPModes.
Q-Chem logs use printed Cartesian modes. Use one complete harmonic
analysis per file. Printed displacements have limited precision. They are
mass weighted, projected and orthogonalized. Check isotope masses when logs
lack printed masses, as the fallback uses standard weights. Imaginary or
zero vibrational modes require revisiting the optimization. Inspect low
torsional modes and large conformational changes before relying on harmonic rates.

## Electronic inputs and approximations

Use the usual NEMO SP outputs with oscillator strengths, SOC, permanent dipoles,
excited-state transitions and solvent information. The code uses the vacuum
DFT reference plus the appropriate excitation energy in a vacuum/PCM pair.
For single-PCM EOM-CCSD it uses the CCSD total plus the difference between
SCF solute internal and free energies as an approximate zero-field reference.
The EOM excitation energies retain the existing NEMO single-PCM approximation.
An actual vacuum CCSD calculation is preferable for checking this estimate.
If prompted for a missing reference, supply the ground total at that geometry
in Hartree. The Python API also accepts a `references` mapping in Hartree.

The model adds the harmonic ZPE difference once. Equilibrium solvent shifts
use the endpoint gamma and chi parameters. Reorganization for S0 pairs
uses the excited minimum's chi. The S1/T1 pair shares the mean squared
spin-summed SOC and mean pair susceptibility from both endpoint SPs.
Triplet initial states use the usual factor of one third. This symmetric
Condon approximation can fail when couplings vary strongly. No HT terms
are inferred from two endpoints.

For IC, select `auto` to look for a Q-Chem S0/S1 derivative coupling
**with ETF** in the S1 SP (including a separate singlet NAC job in the
same output). Otherwise supply a text file with three real columns per atom
in inverse bohr, in the S1 SP Cartesian frame, or select `none`. Use a
derivative coupling, not an energy-weighted coupling or gradient. Missing
ETF data omit the IC channel. The model contracts the constant derivative
coupling with the nuclear momentum operator, retaining mode interference.
It neglects second derivatives and geometry dependence of the vector.
`S1~>S0` is IC, `S1->S0` is fluorescence. The coupling column for IC reports
the square root of the zero-time momentum correlation in meV.

## Numerical checks and API

The default temperature is 300 K. Regenerate for each temperature.
The adjustable residual Gaussian sigma (default 0.015 eV) enters in quadrature
with the solvent width. It is an assumed linewidth, not an uncertainty.
Check sensitivity to that choice, especially for gas-phase rates.
The time step defaults to 0.10 fs. The grid extends to eight residual damping
times. Halve the step to check aliasing and convergence, especially for
large displacements. The code reports a warning and zero for resonance
integrals below 1e-12 of the absolute-integrand scale. Such rates are unresolved.
Single-row statistical errors of zero do not measure model accuracy.
For new zp S1/T1 pairs the residual Gaussian acts as a thermal bath.
Its centroid shifts by +sigma²/(2 kBT) in both directions (`balance_shift`
in eV). This preserves the thermal forward/reverse ratio with the triplet
spin factor and vibrational partition functions. A finite width still affects
the absolute rates. Optical bands, ground-state channels, Cartesian calculations
and previously generated LX files retain symmetric residual broadening.
Use this branch in the viewer as well so that the new centroid is applied. Dense matrix operations scale cubically
with the number of modes at each time point.

```python
from nemo.fc import build
from nemo.analysis import Ensemble

paths = build({"S0": ("s0.fchk", "s0.out"),
               "S1": ("s1.fchk", "s1.out"),
               "T1": ("t1.fchk", "t1.out")}, temperature=300, nac="auto")
s1 = Ensemble(paths["S1"])
rates, emission, breakdown = s1.complete_emi((2.38, 1.496))
absorption = Ensemble(paths["S0"]).absorption((2.38, 1.496))
```

HDF5 schema version 1 stores the single electronic row in `ensemble`,
metadata in `scalars`, and one group per target in `fc`. Each group stores
the complex, unbroadened correlation `corr`, optional `ic` (eV squared),
and scalar attributes including dt in fs, signed final-minus-initial e00
and residual width in eV. The time origin is zero. No original log files
are needed for solvent scans. Legacy CSV files still use the CSV reader.
The old two_ic fixed-format reader imports electronic data and dipole directions
only. Old IC tables cannot substitute for momentum correlations.

## Experimental Herzberg–Teller calculation

Choose `ht` at the option 10 model prompt or use
`fc.build(inputs, ht=True, nac="auto", prefix="FCHT")`. This adds linear
operators to the default SP-constrained model. Use a separate prefix for
the ordinary FC comparison. Use this branch of NEMO with NEMOView.
Older readers may ignore the additional traces.

For each geometry use one Q-Chem batch with the same restricted reference,
atom order, basis, functional and TDA settings. Separate jobs with `@@@`.
Use `$molecule read` and `SCF_GUESS READ` after the first step.

1. Mixed vacuum SP with CALC_SOC and STS_MOM.
2. Usual mixed PCM SP for the NEMO solvent correction.
3. Vacuum singlets only with STS_MOM and CALC_NAC. Include root zero and
   all singlets in the derivative coupling list.
4. Vacuum triplets only with STS_MOM and CALC_NAC. Include all triplets
   starting at one. Only the T1 geometry needs this step for this model.

For five roots per spin, set CIS_DER_NUMSTATE to 6 and 5 respectively.
Expect 15 singlet and 10 triplet ETF vectors. Check that the local Q-Chem
version supports triplet-only NACs together with signed transition moments.
Keep all steps in the same log. The parser checks same-spin root energies
and rotates the NAC vectors into the frequency frame. It aligns relative
signs using a connected set of signed transition dipoles at the same
geometry. Ambiguous signs, inconsistent moments, incomplete pairs and
unresolved roots cause errors. SCF guesses alone cannot align phases.

| Channel | Expansion |
| --- | --- |
| S0 absorption and S1 fluorescence | Local transition dipole at each initial minimum |
| T1 phosphorescence | SOC-mixed transition dipole at T1 with a fixed-basis Hamiltonian response |
| S1 ↔ T1 | Common T1 SOC operator transformed to S1 with the fitted rotation and displacement |
| T1 to S0 nonradiative | Ground–triplet SOC at T1 |
| S1 to S0 IC | Existing momentum correlation, independently selectable |
| Higher roots without frequency pairs | Existing electronic treatment |

The optical HT response uses real spin-free TDA roots. For each same-spin
pair in the retained space, form the off-diagonal Hamiltonian derivative
`H′_ij = (E_j - E_i) D_ij` with the vacuum gap and ETF derivative coupling.
Rotate this derivative into the SOC eigenbasis. The response denominators
use the mixed energies in the chosen field. Specify `ht_dielec=(epsilon, n)`
for solvent-specific operators. The legacy singlet-only vacuum path still
uses the equivalent spin-free dipole response.

Only rotations to calculated roots outside the diagonalized space enter
the explicit optical operator derivatives. Counting internal rotations
there too would duplicate their effect. Nonradiative SOC derivatives keep
the full spin-free rotation. The model omits diagonal energy gradients,
solvent-potential derivatives and intrinsic SOC operator derivatives.
A resolved close pair of higher roots can be retained together. A gap
of 1 meV or less at the first excited root or across the retained-space
boundary requires separate treatment. Check convergence in root count.

The parser assumes the ETF
vector printed for i,j is ⟨i|∂j⟩ in inverse bohr. Verify the sign and
magnitude against phase-aligned directional finite differences before
using interference terms quantitatively. A common T1 expansion avoids
assigning a relative electronic phase across minima. Its constant term
can differ from the default two-endpoint FC average.

The harmonic trace includes the constant, interference and quadratic
intensity contributions of a linear amplitude. The extra LX datasets
`ht_mu` (atomic dipole units squared) and `ht_soc` (eV squared) already
include the electronic strengths. They retain the time-zero thermal
mean square. Reported dipoles and SOCs use its square root. The usual
triplet spin average is applied once to rates. `ht_anchor` records the
expansion geometry and `corr` retains the normalized FC trace.
