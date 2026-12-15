# Film calculations with dielectric relaxation

Use the Python API with a current option 7 CSV ensemble. No new nuclear sampling
or changes to the input file are required. Nonzero fields require finite vacuum
difference dipoles in Debye (dmu columns, two-step logs with STS_MOM true).
All geometries should share a molecular coordinate frame. Check for independent
reorientations by the electronic structure program. LX alone cannot undo them.

## Example loading scan

These are illustrative parameters for one hypothetical film. Replace them
before interpreting results. Use the same seed to compare with migration off.

```python
import pandas as pd
from nemo.solid import Film, Host

data = pd.read_csv("Ensemble_S1_.lx")
for w in (0.01, 0.10):
    film = Film(density=1.1, wt_fraction=w, guest_mass=500, contact_nm=0.8,
                n=1.6, epsilon_static=6.0, relaxation_time_s=2e-9,
                field_rms=0.0, sites=128, seed=13)
    for k in (0, 1e9):
        result = film.simulate(data, "S1", hop_contact=k)
        print(w, k, result.yields, result.sites.residence_s.sum())
        result.spectrum.to_csv(f"film_{w}_{k}.csv", index=False)
```

For absorption use film.absorption with an S0 ensemble. For ESA pass the
matching excited ensemble and initial root. ESA keeps its nominal source.
For phosphorescence use the T1 ensemble, initial="T1" and supply decay_nm
for exchange-like hopping. Determine hop_contact separately for each manifold.
Use radiative_only=True to ignore spin conversion. extra_loss is an optional
uniform loss rate in s⁻¹ for channels absent from the calculation.

## Dielectric kinetics

Supply epsilon_static ≥ n² and a host reaction-field relaxation time in
seconds at the film temperature. This is the time constant for the local
solvation response. A bulk permittivity decay time may require conversion.
No lifetime or relaxation fraction is needed. Use a time-resolved solvation
measurement or scan a range if this parameter is unknown.

* Zero time (default) gives ordinary relaxed NEMO at the supplied epsilon.
  Omitting epsilon_static retains the old optical-only API for zero time.
* Infinite time (np.inf) leaves the host polarized around S0. For a state j
  the unrelaxed vertical energy relative to S0 is
  E_vac + (gamma_s0 − gamma_j) alpha_static − chi_j alpha_optical,
  plus the residual Stark shift. This retains ground-state prepolarization.
  No additional slow reorganization or slow thermal variance enters this
  endpoint. Setting epsilon_static = n² reproduces the older optical model.
* Finite time tau gives a stochastic switch from unrelaxed U to relaxed R
  with rate 1/tau on each visit. Both endpoints use the same LX ensemble
  and residual field. NEMO recomputes root selection, emission, ISC/rISC,
  bandwidths and hopping at each endpoint. Each hop prepares U at the
  destination. This neglects polarization memory on revisits. Each endpoint
  graph uses its own energy differences. The combined kinetics with
  irreversible relaxation need not satisfy equilibrium detailed balance.
* Let k_R include all exits from R, including hops. Integrated balance gives
  t_U/tau = k_R t_R. Eliminating R gives the exact residence-weighted
  generator for integrated yields in this two-state model. The reported
  rates, hops and energy_eV are residence-weighted. unrelaxed_s and relaxed_s
  sum to residence_s per site. For an isolated site the probability of
  reaching R before exiting U is 1/(1 + tau k_U), where k_U excludes relaxation.
  The two endpoint spectra are weighted separately. This model can produce
  two bands and does not resolve continuous spectral diffusion.
* Ground-state absorption assumes prior S0 equilibrium. For finite-time
  ESA pass delay_s measured from local excitation. The nominal-root ESA
  mixture uses exp(−delay_s/tau) for U, ignoring migration and selective
  depletion. It describes local relaxation only.

## Model and accounting

* field_rms is the RMS vector magnitude in V/nm. Independent isotropic
  Gaussian sites have component SD field_rms/sqrt(3). Each site shares a
  single field across all roots and geometries. Apply -Δμ·F once before
  sorting, preserving vacuum oscillator references. Do not feed pre-shifted
  energies, fitted total linewidths or explicit host fields into this model.
* Every site uses the full vibrational ensemble with its own NEMO bandwidth.
  No pooled KDE across sites. The mean ranked excitation energy relative
  to S0 approximates the site energy. No vibrational snapshot is a separate
  trap. The single-geometry NEMO fallback remains a phenomenological width.
* Guest number density in nm⁻³ is 602.214076 times blend density (g/cm³)
  times guest mass fraction divided by guest molar mass (g/mol). Positions
  use periodic random sequential insertion with contact_nm exclusion.
  There is no preferential aggregation or spatial correlation of fields.
* The downhill rate is hop_contact (s⁻¹) times (contact_nm/r)^6 or
  exp[-2(r-contact_nm)/decay_nm]. Uphill rates include exp(-ΔE/kBT)
  using LX kbT. These are effective distance laws, not ab initio couplings.
  Supply a resonant prefactor without an uphill penalty. cutoff_nm limits
  the minimum-image graph. Check convergence in box size, cutoff and seeds.
* For uniform excitation, solve the integrated master equation with a sparse
  linear solve. Each hop conserves population. No additional Boltzmann
  reweighting or empirical red shift is applied. sites contains positions,
  fields, energies and integrated populations in seconds per initial exciton.
  rates lists local exit rates. yields gives first-exit probabilities.
  The spectrum integrates to the radiative probability. ISC and rISC terminate
  the current trajectory. These probabilities exclude recycling, so they
  cannot predict full delayed PLQY. Cost grows with sites times ensemble
  size, and the graph is dense without a cutoff.

## Calibrating hosts

CBP, mCP and DPEPO have separate gas-phase records. To regenerate from
the extracted 20261213 export run `python scripts/import_hosts.py DIRECTORY`.
It verifies all 19 SHA-256 entries before writing any host. Portable JSON
keeps the input hashes, group IDs, energies (Hartree), dipoles (D), electronic
polarizabilities (bohr³), lowest frequencies and atom-ordered rows
[element, x, y, z, CHELPG charge] in Å and e. Job metadata, cluster paths
and unvalidated diffuse runs are excluded.

The loader uses gas-phase electronic Boltzmann weights proportional to
exp[−(E_i−E_min)/(k_B T)] at gas_temperature_K=300 by default, with one
representative per group and unit degeneracies. Energies are ωB97X-D/def2-TZVP
on verified def2-SVP minima. No entropy or zero-point correction is included.
The RMS is sqrt(sum_i w_i |μ_i|²). Inspect group_weights in group order and
weighting for provenance. These gas-phase weights do not establish film populations.

The only bundled optical points are quartz-supported film measurements at
632.8 nm (OPAL 2025, Table 1). The example checks the software at that
reference wavelength. For another wavelength supply wavelength_nm, measured_n
and optical_source from compatible film dispersion data, e.g.
[Zenodo 15051868](https://zenodo.org/records/15051868).
Static permittivity, screening and relaxation times remain uncalibrated.
For these gas-phase records Host.film defaults to zero residual field.
The illustrative packing inputs below have no effect with one site and zero hopping.

```python
host = Host.load("DPEPO", "hosts.json", wavelength_nm=632.8)
film = host.film(density=1.1, wt_fraction=0.10, guest_mass=500,
                 contact_nm=0.8, exclusion_nm=0.9, field_rms=0., sites=1)
result = film.simulate(data, "S1", hop_contact=0.)
```

For separately calibrated dipolar models with epsilon_static > n², Host.film requires an explicit residual field_rms
in V/nm. Use zero unless independent frozen disorder is known. The full
dipolar estimate may overlap with relaxing dipoles, so it is never added
automatically in this case. In the optical-only model the estimate is used
when field_rms is omitted.

Obtain mass in g/mol and conformer-weighted RMS ground-state dipole
in Debye from conformer searches, dispersion-corrected DFT optimizations,
minimum checks and dipole calculations. Use representative segments for
polymers, with matching segment mass. For a first estimate use measured n
and screening = n², then validate local screening and host–guest exclusion
distance against atomistic fields or dilute-film data. For randomly oriented
host dipoles the vector RMS is 0.0299792458 μ_rms sqrt(8πρ_host/(3a³))
divided by screening, where a is exclusion_nm and ρ_host uses the host
mass fraction. This replaces a manually supplied field_rms. The estimate
omits guest-generated fields, multipoles and orientational correlations.
Near-zero net dipole need not imply weak contact fields. Compare against
distributed charges on representative packings before quantitative use.
Guest contact and hopping parameters belong to the pair and film, not
the host record. Fit migration using independent time-resolved or diffusion
data across loadings, keeping the dilute disorder estimate fixed.
