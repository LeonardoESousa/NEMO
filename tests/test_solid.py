from pathlib import Path
import numpy as np
import pandas as pd
import pytest

from nemo import analysis
from nemo.solid import Film, Host, migration, residence, stark

ROOT = Path(__file__).resolve().parents[1]


def ensemble(monkeypatch, initial="S1"):
    monkeypatch.chdir(ROOT / "tests/tddft")
    return analysis.gather_data(initial, save=False)


def test_packing():
    film = Film(1.1, .1, 500, .8, 1.5, .3, 100)
    xyz, length, fields = film.sample()
    assert film.number_nm3 == pytest.approx(.13248709672)
    assert length**3 * film.number_nm3 == pytest.approx(100)
    d = abs(xyz[:, None]-xyz)
    distances = np.linalg.norm(np.minimum(d, length-d), axis=2)
    assert distances[np.triu_indices(100, 1)].min() >= .8
    np.testing.assert_array_equal(fields, film.sample()[2])
    with pytest.raises(ValueError):
        Film(1.1, 10, 500, .8, 1.5, .3)


@pytest.mark.parametrize("decay", [None, .4])
def test_balance(decay):
    xyz = np.array([[.25, 0, 0], [3.25, 0, 0]])
    h = migration(xyz, 4, np.array([0., .05]), .025, 1, 10, decay)
    assert h[1, 0] == pytest.approx(10)
    assert h[0, 1]/h[1, 0] == pytest.approx(np.exp(-2))
    t = residence(h, np.ones(2))
    assert t[0] > t[1]
    assert sum(t) == pytest.approx(1)


def test_stark():
    d = pd.DataFrame({"dmu_s1_x": [1.], "dmu_s1_y": [2.], "dmu_s1_z": [3.]})
    assert stark(d, "s", 1, [1, 0, 0]).item() == pytest.approx(-.020819434)
    with pytest.raises(ValueError, match="dmu"):
        stark(d, "t", 1, [1, 0, 0])


@pytest.mark.parametrize("initial", ["S1", "T1"])
def test_optical_limit(monkeypatch, initial):
    d = ensemble(monkeypatch, initial)
    original = d.copy()
    film = Film(1, .01, 500, .8, 1.5, 0, 3)
    r = film.simulate(d, initial)
    base, _ = analysis.rates(initial, (2.25, 1.5), d.copy())
    np.testing.assert_allclose(r.rates.iloc[0, :-1], base["Rate(s^-1)"])
    np.testing.assert_allclose(r.sites.residence_s, 1/(3*base["Rate(s^-1)"].sum()))
    assert r.sites.energy_eV.std() < 1e-12
    pd.testing.assert_frame_equal(d, original)


def test_film(monkeypatch):
    d = ensemble(monkeypatch)
    film = Film(1, .1, 500, .8, 1.5, .5, 8)
    r = film.simulate(d, "S1", hop_contact=1e9, extra_loss=1e6)
    assert r.sites.energy_eV.std() > 0
    assert r.yields.sum() == pytest.approx(1)
    y = r.spectrum.photons_per_eV.values
    assert np.sum((y[:-1]+y[1:])*np.diff(r.spectrum.Energy)/2) == pytest.approx(r.yields.iloc[0])
    assert film.absorption(ensemble(monkeypatch, "S0")).Total.max() > 0


def test_host():
    with pytest.raises(ValueError, match="Uncalibrated"):
        Host.load("Zeonex", ROOT/"hosts.json")
    host = Host(500, 4., 1.6, 2.5, "test")
    assert host.film(1., .1, 500, .8, .9).field_rms > 0


def polar(tau, **kw):
    return Film(1, .10, 500, .8, 1.5, epsilon_static=6.,
                relaxation_time_s=tau, **kw)


def test_polar_limits(monkeypatch):
    d = ensemble(monkeypatch)
    d["gamma_s0"] = .15
    d["gamma_s1"] = .11
    fast = polar(0, sites=1, field_rms=0).simulate(d, "S1")
    ref, _ = analysis.rates("S1", (6., 1.5), d.copy())
    np.testing.assert_allclose(fast.rates.iloc[0, :-1], ref["Rate(s^-1)"])
    slow = polar(np.inf, sites=1, field_rms=0).simulate(d, "S1")
    expected = (analysis.fetch(d, ["^e_s"]) - analysis.fetch(d, ["^chi_s[1-9]"])*1.25/3.25
                + (.15-analysis.fetch(d, ["^gamma_s[1-9]"]))*5/7)
    assert slow.sites.energy_eV[0] == pytest.approx(expected.min(axis=1).mean())
    assert fast.sites.unrelaxed_s[0] == slow.sites.relaxed_s[0] == 0


@pytest.mark.parametrize("initial", ["S1", "T1"])
def test_relaxation_vs_explicit_generator(monkeypatch, initial):
    d = ensemble(monkeypatch, initial)
    n, tau = 4, 2e-9

    def run(t):
        return polar(t, sites=n, field_rms=.2).simulate(
            d, initial, hop_contact=3e10, extra_loss=2e7)

    u, r, mixed = run(np.inf), run(0), run(tau)
    # Row generator for U -> R at the same site, all arrivals in U.
    q = np.block([[u.hops.toarray(), np.eye(n)/tau],
                  [r.hops.toarray(), np.zeros((n, n))]])
    exits = np.vstack((u.rates, r.rates))
    q -= np.diag(q.sum(axis=1) + exits.sum(axis=1))
    t = np.linalg.solve(-q.T, np.r_[np.ones(n)/n, np.zeros(n)])
    np.testing.assert_allclose(t, np.r_[mixed.sites.unrelaxed_s, mixed.sites.relaxed_s])
    np.testing.assert_allclose(t @ exits, mixed.yields)
    y = mixed.spectrum.photons_per_eV.values
    assert np.sum((y[:-1]+y[1:])*np.diff(mixed.spectrum.Energy)/2) == pytest.approx(mixed.yields.iloc[0])


def test_absorption_clock(monkeypatch):
    d = ensemble(monkeypatch, "S0")
    f = polar(1e-9, sites=1, field_rms=0)
    pd.testing.assert_frame_equal(f.absorption(d), polar(0, sites=1, field_rms=0).absorption(d))
    d = ensemble(monkeypatch)
    with pytest.raises(ValueError, match="delay_s"):
        f.absorption(d, "S1")
    a, b, c = [f.absorption(d, "S1", delay_s=t) for t in (0, 1e-9, 1)]
    np.testing.assert_allclose(b.Total, a.Total/np.e + c.Total*(1-1/np.e))


def test_host_relaxation():
    for t in (-1, np.nan):
        with pytest.raises(ValueError):
            polar(t, field_rms=0)
    host = Host(500, 4., 1.6, 2.5, "test", 6., 1e-9)
    with pytest.raises(ValueError, match="residual"):
        host.film(1., .1, 500, .8, .9)
    film = host.film(1., .1, 500, .8, .9, field_rms=0)
    assert film.relaxation_time_s == 1e-9
    assert film.dielectric == (6., 1.6)


@pytest.mark.parametrize("name,count,rms", [
    ("CBP", 2, 4.576906076e-5), ("mCP", 2, 1.373793568), ("DPEPO", 9, 3.138432844)])
def test_verified_hosts(name, count, rms, monkeypatch):
    host = Host.load(name, ROOT/"hosts.json", wavelength_nm=632.8)
    assert len(host.group_weights) == count
    assert sum(host.group_weights) == pytest.approx(1)
    assert host.rms_dipole_D == pytest.approx(rms)
    assert "300 K" in host.weighting
    assert host.epsilon_static is host.relaxation_time_s is host.screening is None
    film = host.film(1., .01, 500, .8, .9, sites=1)
    assert film.field_rms == 0 and film.dielectric == (host.n**2, host.n)
    d = ensemble(monkeypatch)
    run = film.simulate(d, "S1")
    assert run.hops.nnz == 0
    base, _ = analysis.rates("S1", film.dielectric, d.copy())
    np.testing.assert_allclose(run.rates.iloc[0, :-1], base["Rate(s^-1)"])


def test_require_optical_provenance():
    for nm in (None, 375, 530):
        with pytest.raises(ValueError, match="wavelength"):
            Host.load("mCP", ROOT/"hosts.json", wavelength_nm=nm)
    with pytest.raises(ValueError, match="optical_source"):
        Host.load("CBP", ROOT/"hosts.json", wavelength_nm=375, measured_n=1.8)
    h = Host.load("CBP", ROOT/"hosts.json", wavelength_nm=375, measured_n=1.8,
                  optical_source="synthetic test")
    with pytest.raises(ValueError, match="relaxation_time_s"):
        h.film(1., .1, 500, .8, .9, epsilon_static=6.)
