"""Film kinetics. Units: nm, V/nm, Debye, eV, seconds, g/cm³, g/mol."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from nemo import analysis

DENSITY = 602.214076  # N_A / 10^21


def _positive(**values):
    for name, value in values.items():
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")


def dipolar_rms(number_nm3, dipole_D, exclusion_nm, screening):
    """Vector RMS from uncorrelated point dipoles outside a spherical cavity."""
    _positive(number_nm3=number_nm3, exclusion_nm=exclusion_nm, screening=screening)
    if not np.isfinite(dipole_D) or dipole_D < 0:
        raise ValueError("Invalid RMS dipole")
    return (0.0299792458 * dipole_D / screening
            * np.sqrt(8 * np.pi * number_nm3 / (3 * exclusion_nm**3)))


def stark(data, spin, count, field):
    """Apply one molecular-frame field to all geometries and roots at a site."""
    if not np.any(field):
        return np.zeros((len(data), count))
    mu = analysis._dipole_changes(data, spin, count)
    if not np.isfinite(mu).all():
        raise ValueError(f"Missing dmu_{spin} components. Rebuild LX with option 7 "
                         "from two-step logs with STS_MOM true.")
    return -0.020819434 * (mu @ field)


@dataclass(frozen=True)
class Film:
    density: float
    wt_fraction: float
    guest_mass: float
    contact_nm: float
    n: float
    field_rms: float
    sites: int = 128
    seed: int = 0
    epsilon_static: float | None = None
    relaxation_time_s: float = 0.

    def __post_init__(self):
        _positive(density=self.density, wt_fraction=self.wt_fraction,
                  guest_mass=self.guest_mass, contact_nm=self.contact_nm, n=self.n)
        if self.wt_fraction > 1 or self.n < 1 or self.sites < 1 or not isinstance(self.sites, (int, np.integer)):
            raise ValueError("Require fraction <= 1, n >= 1 and positive integer sites")
        if np.isnan(self.relaxation_time_s) or self.relaxation_time_s < 0:
            raise ValueError("relaxation_time_s must be nonnegative")
        if self.epsilon_static is None:
            if self.relaxation_time_s != 0:
                raise ValueError("Specify epsilon_static for time-dependent relaxation")
        elif not np.isfinite(self.epsilon_static) or self.epsilon_static < self.n**2 - 1e-14:
            raise ValueError("Require finite epsilon_static >= n²")
        if not np.isfinite(self.field_rms) or self.field_rms < 0:
            raise ValueError("Invalid RMS field")

    @property
    def number_nm3(self):
        return DENSITY * self.density * self.wt_fraction / self.guest_mass

    @property
    def dielectric(self):
        return (self.n**2 if self.epsilon_static is None else self.epsilon_static, self.n)

    def _endpoints(self):
        if self.relaxation_time_s == 0 or self.dielectric[0] == self.n**2:
            return (False,)
        if np.isinf(self.relaxation_time_s):
            return (True,)
        return (True, False)

    def sample(self):
        """Random sequential insertion in a periodic cube. Independent field stream."""
        length = (self.sites / self.number_nm3)**(1/3)
        a, b = np.random.SeedSequence(self.seed).spawn(2)
        rng = np.random.default_rng(a)
        xyz = np.empty((self.sites, 3))
        if length < self.contact_nm:
            raise ValueError("Periodic box smaller than contact distance")
        for i in range(self.sites):
            for _ in range(2000):
                p = rng.random(3) * length
                d = np.abs(xyz[:i] - p)
                if np.all(np.sum(np.minimum(d, length-d)**2, axis=1) >= self.contact_nm**2):
                    xyz[i] = p
                    break
            else:
                raise ValueError("Packing failed. Check contact distance and density.")
        fields = np.random.default_rng(b).normal(size=xyz.shape) * self.field_rms / np.sqrt(3)
        return xyz, length, fields

    def absorption(self, data, initial="S0", nstates=-1, *, delay_s=None):
        """S0 is equilibrated. ESA delay is the age since preparation on this site."""
        if "ensemble" in data and not data.ensemble.str.upper().eq(initial.upper()).all():
            raise ValueError("Use the matching initial-state ensemble")
        _, _, fields = self.sample()
        endpoints = (False,) if initial.lower() == "s0" else self._endpoints()
        weights = [1.]
        if len(endpoints) == 2:
            if delay_s is None or not np.isfinite(delay_s) or delay_s < 0:
                raise ValueError("Specify a finite nonnegative delay_s for ESA")
            x = -delay_s / self.relaxation_time_s
            weights = [np.exp(x), -np.expm1(x)]
        curves = [analysis.absorption(initial, self.dielectric, data.copy(),
                                      nstates=nstates, _site_field=f, _unrelaxed=u)
                  for u in endpoints for f in fields]
        return _combine(curves, np.repeat(weights, self.sites)/self.sites, "Total")

    def _local(self, data, initial, fields, radiative_only, extra_loss, unrelaxed):
        curves, channels = [], []
        for field in fields:
            result = analysis.rates(initial, self.dielectric, data.copy(),
                                    radiative_only=radiative_only, _site_field=field,
                                    _unrelaxed=unrelaxed)
            if radiative_only:
                curve = result
                channels.append({initial.upper()+"->S0": curve.rate})
            else:
                table, curve = result
                channels.append(dict(zip(table.Transition, table["Rate(s^-1)"])))
            curves.append(curve)
        rates = pd.DataFrame(channels)
        rates["extra_loss"] = extra_loss
        energies = np.array([s.attrs["site_eV"] for s in curves])
        return curves, rates, energies

    def simulate(self, data, initial, *, hop_contact=0., decay_nm=None,
                 cutoff_nm=None, extra_loss=0., radiative_only=False):
        """Single manifold, uniform excitation. ISC and other exits are sinks."""
        if "ensemble" in data and not data.ensemble.str.upper().eq(initial.upper()).all():
            raise ValueError("Use the matching initial-state ensemble")
        if not radiative_only and not any(c.startswith("soc_") for c in data):
            raise ValueError("Missing SOC data. Request radiative_only=True for emission alone.")
        kbt = float(data.kbT.iloc[0])
        _positive(kbt=kbt)
        if not np.allclose(data.kbT, kbt):
            raise ValueError("Mixed ensemble temperatures")
        if not np.isfinite(extra_loss) or extra_loss < 0:
            raise ValueError("Invalid extra loss rate")
        xyz, length, fields = self.sample()
        endpoints = self._endpoints()
        local = [self._local(data, initial, fields, radiative_only, extra_loss, u)
                 for u in endpoints]
        graphs = [migration(xyz, length, e, kbt, self.contact_nm,
                            hop_contact, decay_nm, cutoff_nm) for _, _, e in local]
        curves, rates, energies = local[0]
        hops = graphs[0]
        relaxed = np.full(self.sites, float(not endpoints[0]))
        fresh = 1 - relaxed
        if len(local) == 2:
            # Integrated balance of relaxed population: t_U/tau = k_out,R t_R.
            # Eliminating R avoids ill-conditioning even for sub-ps relaxation.
            rc, rr, re = local[1]
            out = rr.sum(axis=1, skipna=False).to_numpy() + graphs[1].sum(axis=1).A1
            if np.any(~np.isfinite(out)) or np.any(out <= 0):
                raise ValueError("Relaxed state requires a finite exit rate")
            with np.errstate(over="ignore", divide="ignore"):
                x = self.relaxation_time_s * out
                relaxed = 1 / (1 + x)
                fresh = 1 / (1 + 1 / x)
            rates = rates.mul(fresh, axis=0) + rr.mul(relaxed, axis=0)
            hops = diags(fresh) @ hops + diags(relaxed) @ graphs[1]
            energies = fresh * energies + relaxed * re
            curves = curves + rc
        times = residence(hops, rates.sum(axis=1, skipna=False).to_numpy())
        sites = pd.DataFrame(np.column_stack((xyz, fields, energies, times)),
                             columns="x y z Fx Fy Fz energy_eV residence_s".split())
        sites["hop_out"] = np.asarray(hops.sum(axis=1)).ravel()
        sites["relaxed_s"] = times * relaxed
        sites["unrelaxed_s"] = times * fresh
        weights = np.r_[times*fresh, times*relaxed] if len(local) == 2 else times
        return FilmResult(sites, rates, hops, rates.T @ times,
                          _combine(curves, weights, "Diffrate"))


@dataclass
class FilmResult:
    sites: pd.DataFrame
    rates: pd.DataFrame
    hops: csr_matrix
    yields: pd.Series
    spectrum: pd.DataFrame


def migration(xyz, length, energy, kbt, contact, rate, decay=None, cutoff=None):
    """Row i -> column j. Symmetric distance factor times Metropolis acceptance."""
    size = len(energy)
    if rate == 0:
        return csr_matrix((size, size))
    _positive(rate=rate, kbt=kbt, contact=contact)
    if decay is not None:
        _positive(decay=decay)
    if cutoff is not None:
        _positive(cutoff=cutoff)
    pairs = cKDTree(xyz, boxsize=length).query_pairs(
        np.inf if cutoff is None else cutoff, output_type="ndarray")
    i, j = pairs.T
    d = np.abs(xyz[i] - xyz[j])
    r = np.linalg.norm(np.minimum(d, length-d), axis=1)
    pref = rate * ((contact/r)**6 if decay is None else np.exp(-2*(r-contact)/decay))
    gap = (energy[j] - energy[i])/kbt
    return csr_matrix((np.r_[pref*np.exp(-np.maximum(gap, 0)),
                             pref*np.exp(-np.maximum(-gap, 0))],
                       (np.r_[i, j], np.r_[j, i])), shape=(size, size))


def residence(hops, loss):
    """Integrated site populations per excitation, solving -Q^T t = p(0)."""
    if np.any(~np.isfinite(loss)) or np.any(loss < 0):
        raise ValueError("Invalid local rates")
    matrix = diags(loss + np.asarray(hops.sum(axis=1)).ravel()) - hops.T
    times = spsolve(matrix.tocsr(), np.full(len(loss), 1/len(loss)))
    if np.any(times < 0) or not np.isclose(times @ loss, 1, rtol=1e-7):
        raise ValueError("Singular or ill-conditioned kinetics. Check loss and hop rates.")
    return times


def _combine(curves, weights, column):
    # Preserve each site's integrated weight when remeshing shifted spectra.
    lo = min(c.Energy.min() for c in curves)
    hi = max(c.Energy.max() for c in curves)
    grid = np.linspace(lo, hi, max(2, int(np.ceil((hi-lo)/0.005))+1))
    total = np.zeros_like(grid)
    for curve, weight in zip(curves, weights):
        y = np.interp(grid, curve.Energy, curve[column], left=0, right=0)
        if column == "Diffrate" and curve.rate:
            area = np.sum((y[:-1]+y[1:])*np.diff(grid)/2)
            if area <= 0:
                raise ValueError("Unresolved emission spectrum")
            y *= curve.rate / area
        total += weight*y
    return pd.DataFrame({"Energy": grid, "photons_per_eV" if column == "Diffrate" else column: total})


@dataclass(frozen=True)
class Host:
    """One calibrated host or polymer segment. Density is supplied per blend."""
    mass: float
    rms_dipole_D: float
    n: float
    screening: float | None
    source: str
    epsilon_static: float | None = None
    relaxation_time_s: float | None = None
    group_weights: tuple = ()
    weighting: str = ""
    wavelength_nm: float | None = None

    def film(self, density, wt_fraction, guest_mass, contact_nm, exclusion_nm, **kwargs):
        _positive(mass=self.mass)
        rho = DENSITY * density * (1-wt_fraction) / self.mass
        if self.group_weights and "field_rms" not in kwargs:
            # Gas-phase dipoles alone do not calibrate static film disorder.
            kwargs["field_rms"] = 0.
        kwargs.setdefault("epsilon_static", self.epsilon_static)
        if self.group_weights and kwargs["epsilon_static"] is not None and kwargs["epsilon_static"] > self.n**2:
            if "relaxation_time_s" not in kwargs and self.relaxation_time_s is None:
                raise ValueError("Supply compatible film relaxation_time_s for a polar calculation")
        kwargs.setdefault("relaxation_time_s", self.relaxation_time_s or 0.)
        if "field_rms" in kwargs:
            rms = kwargs.pop("field_rms")
        elif kwargs["epsilon_static"] is not None and kwargs["epsilon_static"] > self.n**2:
            raise ValueError("Specify residual field_rms (0 if unknown) to avoid "
                             "counting relaxing host dipoles twice")
        else:
            rms = dipolar_rms(rho, self.rms_dipole_D, exclusion_nm, self.screening)
        return Film(density, wt_fraction, guest_mass, contact_nm, self.n, rms, **kwargs)

    @classmethod
    def load(cls, name, database, *, wavelength_nm=None, gas_temperature_K=300.,
             measured_n=None, optical_source=None):
        import json
        with open(database, encoding="utf-8") as handle:
            record = json.load(handle)[name]
        if "baseline" in record:
            from pathlib import Path
            if wavelength_nm is None:
                raise ValueError("Specify wavelength_nm for a measured film index")
            _positive(wavelength_nm=wavelength_nm, gas_temperature_K=gas_temperature_K)
            if measured_n is None:
                optics = next((o for o in record["optics"] if o["wavelength_nm"] == wavelength_nm), None)
                if optics is None:
                    raise ValueError("No measured index at this wavelength. Supply measured_n and optical_source")
                measured_n, optical_source = optics["n"], optics["source"]
            if not optical_source or not np.isfinite(measured_n) or measured_n < 1:
                raise ValueError("Require measured_n >= 1 and optical_source")
            baseline = json.loads((Path(database).parent/record["baseline"]).read_text())
            if baseline["host"] != name:
                raise ValueError("Host data mismatch")
            groups = baseline["records"]
            energy = np.array([g["E_Eh"] for g in groups])
            mu = np.array([g["dipole_D"] for g in groups])
            weights = np.exp(-(energy-energy.min())*315775.0248/gas_temperature_K)
            weights /= weights.sum()
            rms = np.sqrt(weights @ np.sum(mu**2, axis=1))
            method = (f"Gas-phase electronic Boltzmann at {gas_temperature_K:g} K, "
                      "wB97X-D/def2-TZVP, unit group degeneracy, no thermal corrections")
            return cls(record["mass"], float(rms), measured_n, None,
                       f'{record["source"]}, {record["baseline"]}, {optical_source}',
                       group_weights=tuple(weights.tolist()), weighting=method,
                       wavelength_nm=wavelength_nm)
        if None in record.values():
            raise ValueError(f"Uncalibrated host {name}. Supply the missing host data.")
        return cls(**record)
