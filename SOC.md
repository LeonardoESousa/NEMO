# TDA phosphorescence and intersystem crossing

Use the usual menu options 6 and 7 or `nemo -e job.log T1`. TDA
phosphorescence now uses SOC diagonalization automatically. No new
quantum chemistry job is needed if the original output contains the
signed tables. Existing LX files retain their stored oscillator strengths.
Re-gather the logs in a separate directory to compare predictions.

```python
from nemo.analysis import gather_data, rates
from nemo.soc import diagnostics, isc_diagnostics

data = gather_data("T1", filename="job.log", save=False)
result, spectrum = rates("T1", [2.77, 1.59], data=data)
print(diagnostics("job.log"))
print(isc_diagnostics("job.log", singlet=1))
```

## Input and states

Supply closed-shell Q-Chem TDA logs with both spin manifolds, `CALC_SOC TRUE`
and `STS_MOM TRUE`. Validated builds are 5.2.2, 5.3.1, 5.4.2, 6.0.2,
6.2.0, 6.3.0 and 6.4.0. Unvalidated conventions, full TDDFT,
`CALC_SOC 2` and incomplete signed blocks are rejected for TDA
phosphorescence. The separate EOM-CCSD implementation is unchanged.

Nemo diagonalizes one Hermitian matrix per geometry with S0, the retained
excited singlets and three components of each retained triplet. It uses
the first electronic job and resolves small splittings from matching
total energies when available. It reads all six signed nonzero components
per distinct triplet pair, aligns them to the singlet–triplet convention
and constructs the reverse blocks by conjugate transposition. Spin order
within each root is 0, +1, −1. Dipoles include permanent moments and
conserve spin projection. The transformation is `U.conj().T @ mu @ U`.

The lowest eigenstate is the ground state. A global maximum-weight assignment
maps the others to their spin-free parents, using three slots per triplet
and the total weight in its three-dimensional subspace. At strong mixing,
individual parent labels can be ambiguous. Intensity borrowing stays finite
when the spin-free gap vanishes.

Triplet files store `diagonalized_soc=1` and the spin-summed `osce_tN`
strengths. Emission rates average the three sublevels once. Stored
strengths use the spin-free reference gap for Nemo's photon energy
rescaling. Changing solvent after gathering reorders the parents and
updates the photon energies but does not rediagonalize the Hamiltonian.
Singlet spectra and kinetic populations retain their original definitions.

## Assessing ISC

Both diagnostics use all roots of the first job before solvent reordering.
`diagnostics` reports mixed excitation energies relative to the mixed
ground state, shifts in eV, parent overlaps and singlet weights.
For a gap shift subtract the two rows' shifts. Rows within a triplet
are ordered by energy and have no unique spin-projection label.

`isc_diagnostics` diagonalizes only the triplet block and rotates the
S–T coupling vector into that basis. This keeps S–T SOC as the transition
operator. Gaps are initial minus final energies. Compare the sum of
`sublevel_soc2_eV2` per parent to the first `parent_soc2_eV2` value
within that parent. Summed over all parents the two strengths must agree.
No broadening or population factors are included.

Neither diagnostic changes production ISC or rISC. Using the full
avoided-crossing gap with the original S–T coupling would include the
same interaction in the energies and as the perturbation. Transitions
between fully mixed eigenstates require a model of their coupling to
nuclear motion or the environment.

## FC and Herzberg–Teller calculations

Option 10 and `fc.build(inputs, ht=True)` use the same T1 mixing.
The analytic response includes the dipole derivative and changes in
the mixed ground state and T1 subspace from both S–T and T–T SOC
derivatives. It retains the existing fixed spin-free energies and NAC
approximation, which omits explicit SOC operator derivatives. Parallel
transport removes rotations within T1. In a residual exact degeneracy
with another manifold the code warns and omits the undefined rotations.
Small mixed-state gaps can still produce large derivatives.
