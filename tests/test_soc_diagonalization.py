"""Resonance, coherent interference and integration of the spin-mixed dipoles."""
from pathlib import Path

import numpy as np
import pytest

from nemo import analysis, soc


@pytest.mark.parametrize("delta", [0., 1e-8, -1e-8, .1, -.1])
def test_avoided_crossing(delta):
    h = np.zeros((2, 1, 3), complex)
    h[1, 0, 0] = .002j
    e, u = soc.solve([2.+delta], [2.], h, np.zeros((3, 3)))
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
    _, u = soc.solve([3.], [2.], h, np.zeros((3, 3)))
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
    new = analysis.gather_data("T1", filename=str(log))
    assert new.diagonalized_soc.iloc[0] == 1
    assert new.osce_t1.iloc[0] > 0
    np.testing.assert_array_equal(new.osce_t1, old.osce_t1)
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


@pytest.mark.parametrize("release", ["5.4.2", "6.3.0"])
def test_signed_triplet_blocks(release):
    # CH2S, T1 to T2. Spinor Slater-Condon reconstruction from Q-Chem
    # orbitals and amplitudes in the same phases as STS_MOM. Order 0,+1,-1.
    expected = np.array([[0, -4.065055+112.910071j, -4.065055-112.910071j],
                         [4.065055+112.910071j, -3.806259j, 0],
                         [4.065055-112.910071j, 0, 3.806259j]])
    rows = (["4.065055 + 112.910071i", "-4.065055 + 112.910071i",
             "-4.065055 + 112.910071i", "0 + 3.806259i",
             "4.065055 + 112.910071i", "0 - 3.806259i"] if release.startswith("5") else
            ["4.065055 - 112.910071i", "4.065055 + 112.910071i",
             "-4.065055 - 112.910071i", "0 + 3.806259i",
             "-4.065055 + 112.910071i", "0 - 3.806259i"])
    text = f"Q-Chem {release} for Intel\ncalc_soc true\nTDDFT/TDA Excitation Energies\n"
    pairs = [(0, 1), (0, -1), (1, 0), (1, 1), (-1, 0), (-1, -1)]
    for (a, b), row in zip(pairs, rows):
        text += (f"SOC between the T1 (ms={a}) state and excited triplet states (ms={b}):\n"
                 f"T2(ms={b}) {row} cm-1\n\n")
    tt = soc.triplet_soc(text, 2)
    np.testing.assert_allclose(tt[:3, 3:]/soc.CM, expected)
    np.testing.assert_array_equal(tt, tt.conj().T)
    with pytest.raises(ValueError, match="Incomplete"):
        soc.triplet_soc(text.rsplit("SOC between", 1)[0], 2)


def test_triplet_mixing_and_diagnostics():
    # A pure T1/T2 avoided crossing shifts the eigenvalues even with zero S-T SOC.
    tt = np.zeros((6, 6), complex)
    tt[1, 4], tt[4, 1] = .003j, -.003j
    e, _ = soc.solve([3.], [2., 2.], np.zeros((2, 2, 3)), tt)
    np.testing.assert_allclose(np.sort(e[2:]), [1.997, 2., 2., 2., 2., 2.003])
    log = Path(__file__).parent / "tddft/Geometries/Geometry-1-.log"
    result = soc.diagnostics(log)
    assert (result.parent == "T1").sum() == 3
    assert result.singlet_weight.sum() == pytest.approx(6)
    assert result.mixed_eV.iloc[0] == 0.
    assert result.shift_eV.abs().max() > 0


def test_isc_triplet_rotation_preserves_total_strength():
    log = Path(__file__).parent / "tddft/Geometries/Geometry-1-.log"
    channels = soc.isc_diagnostics(log, singlet=1)
    groups = channels.groupby("parent")
    assert (groups.size() == 3).all()
    original = groups.parent_soc2_eV2.first().sum()
    assert original > 0
    assert channels.sublevel_soc2_eV2.sum() == pytest.approx(original, rel=1e-12, abs=0)
    assert (channels.gap_eV-channels.dressed_gap_eV).abs().max() > 0
    with pytest.raises(ValueError, match="Singlet index"):
        soc.isc_diagnostics(log, singlet=99)
