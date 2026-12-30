import numpy as np
import pandas as pd
import pytest

from nemo import analysis, parser


def test_emission_isc_and_absorption_use_the_nominal_root_and_solvent_energies():
    eps, nr, kbt = 4.0, 1.5, 0.026
    static = (eps - 1) / (eps + 1)
    optical = (nr**2 - 1) / (nr**2 + 1)
    slow = static - optical
    chi_s1, chi_s2, chi_t1 = 0.1, 0.3, 0.2
    e_s1, e_s2, e_t1 = 2.1, 2.25, 2.0
    data = pd.DataFrame({
        "kbT": [kbt],
        "e_s1": [e_s1], "e_s2": [e_s2], "e_t1": [e_t1],
        "chi_s1": [chi_s1], "chi_s2": [chi_s2], "chi_t1": [chi_t1],
        "gamma_s0": [0.0], "gamma_s1": [0.0], "gamma_s2": [0.0], "gamma_t1": [0.0],
        "osce_s1": [0.1], "osce_s2": [0.2], "osc_s2": [0.25],
        "soc_s1_t1": [1e-4], "soc_s2_t1": [4e-4],
    })
    # Signed, perpendicular dipole-change vectors: cross term is zero
    # for S1 -> T1; antiparallel vectors for S1 -> S2 maximize it.
    for state, vector in {"s1": (1., 0., 0.), "s2": (-1., 0., 0.), "t1": (0., 1., 0.)}.items():
        for axis, value in zip("xyz", vector):
            data[f"dmu_{state}_{axis}"] = value
    eq_s1 = e_s1 - chi_s1 * static
    eq_s2 = e_s2 - chi_s2 * static
    photon_s1 = eq_s1 - chi_s1 * slow
    assert eq_s2 - chi_s2 * slow < photon_s1  # lower photon, not a change of source
    assert eq_s1 < eq_s2
    results, emission, detail = analysis.rates("S1", (eps, nr), data, detailed=True)
    np.testing.assert_allclose(detail["eng"], photon_s1)
    np.testing.assert_allclose(emission["Error"], 0)
    isc = results.set_index("Transition").loc["S1~>T1"]
    assert isc["AvgCoupling(meV)"] == pytest.approx(0.1)
    isc_gap = e_t1 - chi_t1 * static - eq_s1 + (chi_s1 + chi_t1) * slow
    assert isc["AvgDE+L(eV)"] == pytest.approx(isc_gap)

    _, esa = analysis.absorption("S1", (eps, nr), data, detailed=True)
    esa_gap = eq_s2 - eq_s1 + (np.sqrt(chi_s1) + np.sqrt(chi_s2))**2 * slow
    np.testing.assert_allclose(esa["eng_s2"], esa_gap)

    data = data.assign(osc_s1=data["osce_s1"], osc_s2=data["osce_s2"])
    _, absorption = analysis.absorption("S0", (eps, nr), data, detailed=True)
    np.testing.assert_allclose(absorption["eng_s1"], e_s1 - chi_s1 * optical)


def test_weighted_bandwidth_adds_common_variance_and_ignores_dark_outlier():
    gaps = np.array([0.0, 1.0, 2.0, 100.0])
    weights = np.array([1.0, 1.0, 1.0, 0.0])
    solvent_widths = np.array([0.1, 0.2, 0.7, 0.3])
    widths = analysis.total_reorganization_energy(solvent_widths**2 / 2, 1, gaps, weights)
    assert np.all(np.isfinite(widths))
    extra_var = widths**2 - solvent_widths**2
    assert extra_var[0] > 0
    np.testing.assert_allclose(extra_var, extra_var[0])
    gaps[-1] = -999.
    solvent_widths[-1] = 4.
    shifted = analysis.total_reorganization_energy(solvent_widths**2 / 2, 1, gaps, weights)
    np.testing.assert_array_equal(shifted[:3], widths[:3])
    np.testing.assert_allclose(analysis.total_reorganization_energy(0, 1, gaps[:1]), 0.28)


@pytest.mark.parametrize("coupling", [0j, 0.01j])
def test_nonresonant_phosphorescence_borrows_singlet_intensity(tmp_path, monkeypatch, coupling):
    # twocalc_rot uses perturbative phosphorescence; test its weak-SOC limit,
    # not the exact-resonance formula of a diagonalization-based implementation.
    # The parser now determines the SOC convention from the vacuum log header.
    # Supply a minimal Q-Chem 6.3 TDA log; the numerical matrices below are mocked.
    monkeypatch.chdir(tmp_path)
    (tmp_path / "Geometries").mkdir()
    (tmp_path / "Geometries" / "mock.log").write_text(
        "Q-Chem 6.3.0 for Intel\n"
        "calc_soc true\n"
        "TDDFT/TDA Excitation Energies\n"
        "Have a nice day\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(parser, "_state_numbers",
                        lambda file, spin: ["1"] if spin == "Singlet" else ["2"])
    def dipoles(file, ids, table, root):
        if table == "Transition Moments Between Ground and Singlet Excited States":
            return np.array([[1., 0., 0.]])
        if table == "Transition Moments Between Triplet Excited States":
            return np.empty((0, 3))
        return np.zeros((1, 3))
    monkeypatch.setattr(parser, "pega_dipolos", dipoles)
    monkeypatch.setattr(parser, "soc_s0", lambda *args: np.zeros((1, 1), dtype=complex))
    monkeypatch.setattr(parser, "soc_t1",
                        lambda file, m, i: np.array([[coupling if m == "1" else 0j]]))
    es, et = 3.0, 2.0
    oscillator = parser.phosph_osc("mock.log", 1, np.array([es]), np.array([et]))
    prefactor = 2 * parser.MASS_E * (8.4783533e-30)**2 / (3 * parser.E_CHARGE * parser.HBAR_J**2)
    expected = prefactor * et * abs(coupling / (et - es))**2
    np.testing.assert_allclose(oscillator, [[expected]], rtol=1e-12, atol=0)
