"""Resonance, coherent interference and integration of the spin-mixed dipoles."""
from pathlib import Path

import numpy as np
import pytest

from nemo import analysis, soc


@pytest.mark.parametrize("delta", [0., 1e-8, -1e-8, .1, -.1])
def test_avoided_crossing(delta):
    h = np.zeros((2, 1, 3), complex)
    h[1, 0, 0] = .002j
    e, u = soc.solve([2.+delta], [2.], h)
    split = np.hypot(delta, .004)
    np.testing.assert_allclose(np.ptp(e[1:]), split, atol=1e-14)
    # One bright sublevel and two dark ones. The borrowed fraction is
    # bounded by one half even when the spin-free levels coincide.
    expected = .5*(1-abs(delta)/split)
    assert np.linalg.norm(u[1, 2:])**2 == pytest.approx(expected)
    np.testing.assert_allclose(u.conj().T @ u, np.eye(5), atol=1e-14)


def test_complex_dipoles_and_origin():
    s = np.zeros((2, 2, 3))
    s[1, 0] = s[0, 1] = [1., 0., 0.]
    t = np.zeros((1, 1, 3))
    t[0, 0, 0] = 2.
    h = np.array([[[1j, 1+2j, -1+2j]], [[2j, -1j, -1j]]])*1e-6
    _, u = soc.solve([3.], [2.], h)
    mu = soc.dipole_matrix(s, t)
    np.testing.assert_allclose(mu, soc.dipole_matrix(s+17*np.eye(2)[:, :, None], t+17))
    mixed = u.conj().T @ mu[:, :, 0] @ u
    assert np.linalg.norm(mixed[0, 2:])**2 == pytest.approx(
        np.linalg.norm(h[0, 0]+h[1, 0])**2, rel=1e-7, abs=0)


def test_gather_mixed(tmp_path, monkeypatch):
    log = Path(__file__).resolve().parent / "tddft/Geometries/Geometry-1-.log"
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(analysis.nemo.tools, "detect_sigma", lambda: .025)
    old = analysis.gather_data("T1", save=False, filename=str(log))
    new = analysis.gather_data("T1", filename=str(log), diagonalize_soc=True)
    assert new.diagonalized_soc.iloc[0] == 1
    assert new.osce_t1.iloc[0] > 0
    assert new.osce_t1.iloc[0] != old.osce_t1.iloc[0]
    for key in old:
        if not key.startswith("osce_"):
            assert new[key].equals(old[key])
    saved = analysis.Ensemble(str(next(tmp_path.glob("*.lx"))))
    assert saved.data.osce_t1.iloc[0] == pytest.approx(new.osce_t1.iloc[0], rel=1e-5, abs=0)
    # Only the retained states contribute, even with unequal root counts.
    (tmp_path / "Geometries").mkdir()
    (tmp_path / "Geometries/job").write_text(log.read_text())
    reduced = soc.phosph_osc("job", 2, [3., 4.], [2., 2.5, 3.])
    assert reduced.shape == (1, 2) and np.isfinite(reduced).all()
    (tmp_path / "Geometries/job").write_text("calc_soc 2")
    with pytest.raises(ValueError, match="validated"):
        soc.phosph_osc("job", 1, [2.], [2.])


def test_precise_splitting_and_fallback():
    text = ("Total energy = -100.0\n"
            "Total energy for state 1: -99.90000001 au\n"
            "Total energy for state 2: -99.89999999 au\n")
    data = {"spins": ["Triplet", "Singlet"], "indices": [1, 2]}
    s, t = soc.mixing_energies(text, data, [2.7211], [2.7211])
    assert (s-t)[0] == pytest.approx(2e-8*soc.HA)
    assert soc.mixing_energies(text, data, [2.8], [2.7]) == ([2.8], [2.7])


def test_cli_diagonalization(monkeypatch):
    from nemo import __main__ as cli
    calls = []
    monkeypatch.setattr(cli.sys, "argv", ["nemo", "--diagonalize-soc", "-e", "job.log", "T1"])
    monkeypatch.setattr(cli, "gather_data", lambda state, **kw: calls.append((state, kw)))
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 0
    assert calls[0][0] == "T1" and calls[0][1]["diagonalize_soc"]
