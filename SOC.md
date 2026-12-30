# Spin–orbit diagonalization for phosphorescence

Use `nemo --diagonalize-soc` with menu option 6 or 7, or gather a single log
with `nemo --diagonalize-soc -e job.log T1`. The default remains first-order
perturbation theory. Use a separate directory when comparing methods because
ensemble gathering uses the usual output filenames.

```python
from nemo.analysis import gather_data, rates

data = gather_data("T1", filename="job.log", diagonalize_soc=True)
result, spectrum = rates("T1", [2.77, 1.59], data=data)
```

With a directory of geometries, `rates("T1", [2.77, 1.59], diagonalize_soc=True)`
gathers and evaluates directly. The original signed matrix elements are needed
at gather time. Existing LX files keep their recorded strengths. New triplet
files with this option store `diagonalized_soc=1` and use the same `osce_tN`
fields, with the three sublevels summed. The emission rate averages over
those sublevels once, assuming equal populations.

## Electronic model

Supply closed-shell Q-Chem TDA logs with both spin manifolds, `CALC_SOC TRUE`
and `STS_MOM TRUE`. The supported builds are 5.2.2, 5.3.1, 5.4.2, 6.0.2,
6.2.0, 6.3.0 and 6.4.0. The sign convention is the same as in the
perturbative parser. EOM-CCSD, full TDDFT and `CALC_SOC 2` are unsupported
for this option.

Nemo diagonalizes one Hermitian matrix per geometry with S0, the retained
excited singlets and three components of each retained triplet. It uses
the first electronic job and resolves small splittings from matching
total energies when available. Only signed singlet–triplet SOC blocks are
included. No triplet–triplet SOC is inferred from magnitudes. Dipoles include
permanent moments and conserve spin projection. The transformation is
`U.conj().T @ mu @ U`.

The lowest eigenstate is the ground state. A global maximum-weight assignment
maps the others to their spin-free parents, using three slots per triplet
and the total weight in its three-dimensional subspace. At strong mixing,
individual parent labels can be ambiguous. A shared oscillator strength at
an avoided crossing stays finite even when the spin-free gap vanishes.

Only the triplet radiative moments change. Stored strengths use the spin-free
reference gap so Nemo can rescale to the usual solvent-corrected photon
energy. Solvent reordering, singlet spectra, ISC, reverse ISC and kinetic
populations retain their original definitions. The mixing is computed once
at the reference geometry and electronic environment, so changing the solvent
after gathering does not recompute the mixing. This is a radiative correction
within spin-free kinetics. Strongly mixed populations may require a separate
kinetic model.

## FC and Herzberg–Teller calculations

The flag also applies to option 10. For Python use
`fc.build(inputs, ht=True, diagonalize_soc=True)`. The T1 emission operator
uses the same mixing as the Condon calculation. Its derivative includes
changes in the dipole and in both mixed state vectors from the existing
NAC-based SOC response. Spin-free energy derivatives and explicit SOC operator
derivatives remain omitted. Parallel transport removes arbitrary rotations
within T1. In an exact degeneracy with another manifold the code warns and
omits the undefined internal rotations. Very small mixed-state gaps can
still produce large derivatives. The usual same-spin NAC checks still apply.
