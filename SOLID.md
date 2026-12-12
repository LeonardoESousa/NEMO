# Frozen film calculations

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
                n=1.6, field_rms=0.25, sites=128, seed=13)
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

## Model and accounting

* The frozen limit uses epsilon = n² throughout continuum postprocessing.
  This removes slow solvent stabilization and its 2 lambda kBT variance,
  retaining optical polarization. It omits any mean frozen reaction field
  from ground-state prepolarization. Zero field recovers the optical-only
  reference, not a fully relaxing solution. Ordinary NEMO calls are unchanged.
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

Complete the records in hosts.json before use. Null values deliberately
prevent loading. Keep source information including grade, processing,
wavelength and computational method.

```python
host = Host.load("DPEPO", "hosts.json")
film = host.film(density=1.1, wt_fraction=0.10, guest_mass=500,
                 contact_nm=0.8, exclusion_nm=0.9, sites=128, seed=13)
```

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
