import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid

from nemo import analysis


@pytest.mark.parametrize("method", ["emission", "complete_emi"])
def test_wavelength_emission_preserves_photon_rate(monkeypatch, method):
    energy = np.linspace(2.0, 4.0, 10001)

    def fake_rates(*args, detailed, **kwargs):
        spectrum = pd.DataFrame(
            {"Energy": energy, "Diffrate": np.ones_like(energy), "Error": 0.075}
        )
        spectrum.attrs["rate"] = 2.0
        if detailed:
            return {}, spectrum, pd.DataFrame(index=[0])
        return {}, spectrum

    monkeypatch.setattr(analysis, "rates", fake_rates)
    ensemble = analysis.Ensemble.__new__(analysis.Ensemble)
    ensemble.initial = "S1"
    ensemble.data = pd.DataFrame({"geometry": [1]})
    emit = getattr(ensemble, method)
    per_ev = emit((3, 1.4))
    per_nm = emit((3, 1.4), wavelength=True)
    if method == "complete_emi":
        per_ev, per_nm = per_ev[1], per_nm[1]

    hc = 1239.84193
    wavelength = per_nm["Energy"].to_numpy()
    np.testing.assert_allclose(wavelength, hc / energy)
    np.testing.assert_allclose(per_nm["Diffrate"], energy**2 / hc)
    np.testing.assert_allclose(per_nm["Error"], 0.075 * energy**2 / hc)
    assert list(per_nm.columns) == list(per_ev.columns)
    assert per_nm.attrs["rate"] == per_ev.attrs["rate"]
    np.testing.assert_allclose(
        trapezoid(per_nm["Diffrate"][::-1], wavelength[::-1]),
        trapezoid(per_ev["Diffrate"], per_ev["Energy"]),
        rtol=1e-8,
    )
