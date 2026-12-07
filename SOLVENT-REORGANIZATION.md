# Solvent reorganization: migration from NEMO 2.1 / twocalc_rot

The change is in post-processing. It does **not** change the electronic jobs,
the selection in `nemo -c`, the empirical tuner, or the choice of broadening
estimator. It fixes the **input** to that estimator: the solvent variance for
each transition is `2 kBT λ_f(i)`.

## Model

Let `a=(ε−1)/(ε+1)`, `b=(n²−1)/(n²+1)`, with ε ≥ n².
At a given geometry, `χ_j` is the solvent susceptibility of state j relative
to S0; `χ_0=0`. For two excited states, the theory's Eqs. 3–6 give

    χ_f(i) = χ_i + χ_f − 2 √(χ_i χ_f) cos θ
    λ_f(i) = (a−b) χ_f(i)
    E_j(eq) = E_j(vac) − (γ_j + χ_j) a
    Δ_fi(vertical) = E_f(eq) − E_i(eq) + λ_f(i)

θ is the signed-dot-product angle between **permanent dipole changes**
μ_i−μ_0 and μ_f−μ_0. It is not the angle between transition dipoles or
between absolute permanent dipoles. Parallel changes cancel only at equal
susceptibilities; antiparallel changes add. Their dot product is constructed
in one geometry's vacuum frame. χ retains the existing selected PCM correction
(both by default, optionally ss). γ extraction, including the branch's
pre-existing negative-shift clipping, is unchanged. For magnitudes not strictly
proportional to a squared dipole change (e.g. ptLR contributes), combining the
PCM susceptibility and vacuum dipole direction is a **model assumption**.

S0 absorption (Eq. 7) and radiative transitions to S0 (Eq. 8) use a single
excited-state susceptibility. T_n ~> S0 uses the vertical final-minus-initial
gap, opposite in sign to the emitted photon energy.

For emission and ISC/rISC, the requested state is the rank within its spin
manifold after sorting by solvent-equilibrated energy at each geometry. The
selected root supplies the emission oscillator strength, susceptibility, dipole
change and SOCs for all processes from that source. ISC/rISC targets are ranked
by their vertical energies in the selected source's frozen field.

Excited-state absorption (ESA) uses the nominal source in the stored ensemble
order because the LX file contains oscillator strengths from that root only.
ESA targets are ranked by their vertical energies in the nominal source's
frozen field. Existing LX files contain the properties needed for this source
selection.

Per-geometry radiative and nonradiative rates in the breakdown are in s⁻¹. The
unweighted emission spectrum is a rate density in s⁻¹ eV⁻¹ or s⁻¹ nm⁻¹.
Triplet-initial nonradiative rates average the spin-summed kernel over three
triplet sublevels.

## What to rerun

1. Keep the existing LX files separately if reproducing previous results.
   Run option 7 on the original two-step **vacuum + matched PCM** TD-DFT/TDA
   logs, or `nemo -e path/to/log S1` for one geometry. The vacuum block must
   print the ground and excited permanent-dipole tables (`STS_MOM true`).
   Extra columns such as `dmu_s1_x/y/z` and `dmu_t1_x/y/z` store signed
   components in Debye, in the same vacuum-root order as the matched χ fields.
   Missing properties are marked NaN, not zero; a raw-log rebuild is sufficient
   if they were printed. If not, obtain the missing *single-point* properties,
   or report the result as unavailable. No geometry resampling is required to
   correct this particular error.
2. With the new files, run the usual rates/spectra or use `Ensemble` /
   `Molecule`. Recompute ISC, rISC, excited-state absorption and branching/yield-
   weighted spectra. LX files that already contain the dipole-change vectors
   can be used directly for the TD-DFT/TDA rate and spectrum changes.
3. Direction-free old LX remain usable for S0 absorption, raw emission
   (including phosphorescence via `ensemble.emission(dielec)`), and transitions
   where ε = n² or either χ is zero. At finite slow polarization an excited-state
   rate/ESA requiring an undefined angle raises a descriptive error, even if a
   printed SOC is zero: a channel's reported gap still needs a defined angle.
   Regenerate EOM-CCSD ensembles with option 7 from existing single-PCM logs
   containing the permanent dipoles and cavity area. Their χ values already
   have energy units. The signed difference dipoles from the same job supply
   the angular model. EOM excitation energies retain their single-PCM reference.
4. **For the final-state-only solvent model:** pass
   `legacy_reorganization=True` to `nemo.analysis.rates`, `absorption`,
   `Ensemble(...)` or `Molecule(...)`; for menu options 5/6 use
   `nemo --legacy-reorganization`. This intentionally uses χ_f alone for
   excited→excited λ and preserves the previous sign of the T_n ~> S0 summary
   gap. Source selection and rate normalization use the updated convention in
   both modes.

The repaired model changes spectral overlap/rates. It does not test root
populations, validate an S2 ensemble sampled at S1 geometries, establish
anti-Kasha emission, or modify photon-energy/wavelength axis conversions.
