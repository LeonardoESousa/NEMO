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
        Host.load("CBP", ROOT/"hosts.json")
    host = Host(500, 4., 1.6, 2.5, "test")
    assert host.film(1., .1, 500, .8, .9).field_rms > 0
