from io import BytesIO

import numpy as np
import pandas as pd
import pytest

from nemo.analysis import Ensemble, gather_data
from nemo.kinetics import kinetics, relaxation_targets
from nemo.nemo import Molecule


def network(**channels):
    return pd.DataFrame({"Transition": list(channels), "Rate": list(channels.values())})


@pytest.mark.parametrize("spin,source", [("T", "S1"), ("S", "T1")])
def test_nearest_lower_and_multi_step(spin, source):
    for lower in [1, 2]:
        channels = {source+"->S0": 3, source+"~>"+spin+"4": 1, spin+"1->S0": 1}
        if lower == 2:
            channels[spin+"2->S0"] = 2
        rates = network(**channels).sample(frac=1, random_state=5)
        dest = spin + str(lower)
        assert relaxation_targets(rates) == {spin+"4": dest}
        pop = kinetics(rates, source)
        assert pop.attrs["channel_yields_percent"][dest+"->S0"] == pytest.approx(25)
        assert (pop[spin+"4"] == 0).all()
        np.testing.assert_allclose(pop.loc[:, "S0":].drop(columns="PL (s⁻¹)").sum(axis=1), 100)


def test_missing_lowest_does_not_change_spin_or_go_up():
    r = network(**{"S1->S0": 2, "S1~>T1": 8, "T2->S0": 1})
    pop = kinetics(r, "S1")
    assert pop.attrs["unresolved_yields_percent"] == {"T1": 80}
    assert pop.S0.iloc[-1] == pytest.approx(20, abs=.0001)
    assert pop.T1.iloc[-1] == pytest.approx(80, abs=.0001)
    assert (pop.T2 == 0).all()


def test_local_rates_and_population_yields_are_separate(monkeypatch):
    def fake(self, dielec, ensemble_average=False):
        if self.initial == "S1":
            return network(**{"S1->S0": 1, "S1~>T1": 2, "S1~>T2": 1, "S1~>T3": 9})
        return network(**{"T1->S0": 1, "T1~>S1": 1})
    monkeypatch.setattr(Ensemble, "rate", fake)
    def stream(label):
        return BytesIO(f"ensemble,geometry\n{label},1\n".encode())
    mol = Molecule(stream("S1"), stream("T1"), stream("S0"))
    local = mol.rates((3, 1.4))
    assert local.attrs["state_limits"] == (1, 1)
    assert local.Prob.tolist() == pytest.approx([100/3, 200/3, 50, 50])
    for initial, percent in [("S1", 50), ("T1", 25)]:
        pop = mol.kinetics((3, 1.4), initial_state=initial)
        assert pop.attrs["channel_yields_percent"]["S1->S0"] == pytest.approx(percent)
    pd.testing.assert_frame_equal(local, mol.rates((3, 1.4)))
    assert Molecule(stream("T1")).states == ("T1",)
    assert len(mol.rates((3, 1.4), states=(1, 3))) == 6


def test_buffer_never_trims_uploaded_source(monkeypatch):
    monkeypatch.setattr(Ensemble, "rate", lambda *a, **k: network(**{"S2->S0": 9, "S2~>S3": 1}))
    m = Molecule(BytesIO(b"ensemble\nS2\n"))
    assert m.rates((3, 1.4)).Transition.tolist() == ["S2->S0"]


def test_match_metadata():
    from pathlib import Path
    log = Path(__file__).parent / "tddft/Geometries/Geometry-1-.log"
    d = gather_data("S1", save=False, filename=str(log), correction="ss")
    assert d.pcm_correction.tolist() == ["ss"]
    assert d.match_s1.between(0, 1).all()
    assert d.match_t1.between(0, 1).all()
