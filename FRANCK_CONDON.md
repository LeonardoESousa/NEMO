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

## Frequency inputs

Prefer Gaussian 16 `.fchk` with Cartesian force constants and real atomic
weights. Use `formchk input.chk output.fchk` or supply `.chk` when Gaussian's
`formchk` is on PATH. The reader diagonalizes the mass-weighted Hessian after
projecting out translations and rotations. Gaussian logs (prefer HPModes)
and Q-Chem logs with Cartesian modes are accepted. Use one complete harmonic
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
The time step defaults to 0.15 fs. The grid extends to eight residual damping
times. Halve the step to check aliasing and convergence, especially for
large displacements. The code reports a warning and zero for resonance
integrals below 1e-12 of the absolute-integrand scale. Such rates are unresolved.
Single-row statistical errors of zero do not measure model accuracy.
Residual broadening can affect detailed balance. Benchmark both directions
before interpreting small rates. Dense matrix operations scale cubically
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
