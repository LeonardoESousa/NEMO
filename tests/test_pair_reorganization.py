"""Solvatochromism draft Eqs. 1–8: analytical limits and end-to-end entry points."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from nemo import analysis, parser
from nemo.nemo import Molecule
from test_rates_ordering import crossed_states


@pytest.mark.parametrize("ci,cf,v,chi", [(1., 1., [1,0,0], 0.), (1., 4., [1,0,0], 1.),
                         (1., 4., [-1,0,0], 9.), (1., 4., [0,5,0], 5.)])
def test_pair_limits_and_reversal(ci, cf, v, chi):
    u = [3., 0, 0]
    for a,b,x,y in [(ci,cf,u,v), (cf,ci,v,u)]:
        value = analysis.pair_reorganization(a, b, x, y, .2, .8)
        np.testing.assert_allclose(value, chi*.6, atol=1e-15)


def test_invalid_or_unnecessary_angles_and_solvent():
    pair = analysis.pair_reorganization
    missing = [np.nan]*3
    np.testing.assert_allclose(pair([0,2], [3,0], missing, missing, .2, .5), [.9,.6])
    assert pair(2, 3, missing, missing, .5, .5) == 0
    for bad in ([0.,0.,0.], missing):
        with pytest.raises(ValueError, match="dipole-change direction"):
            pair(2, 3, bad, [1,0,0], .2,.5)
    with pytest.raises(ValueError, match="epsilon"):
        pair(1, 1, missing, missing, .5,.2)
    with pytest.raises(ValueError, match="nonnegative"):
        pair(-.01, 1, missing, missing, .2,.5)


def test_qchem_global_root_permanent_vectors():
    log = Path(__file__).parent / "tddft/Geometries/Geometry-1-.log"
    parsed = parser.pega_energias(log, return_dipoles=True)
    s, t = parsed[-2:]
    gs = np.array([.724435, .027358, .066400])
    # In the vacuum property tables S1 is global root 2 and T2 is root 3.
    np.testing.assert_allclose(s[0], -2.541746*(np.array([-1.545363,-.165855,.164017])-gs))
    np.testing.assert_allclose(t[1], -2.541746*(np.array([-.653446,-.023640,.054415])-gs))
    assert len(parser.pega_energias(log)) == 8


def test_excited_state_absorption_uses_nominal_root_at_crossing():
    frame = crossed_states().iloc[:1].copy()
    frame["osc_s2"] = .1
    _, detail = analysis.absorption("S1", (3.,np.sqrt(2)), frame, detailed=True)
    ast, ao = .5, 1/3
    e1, e2, c1, c2 = (frame[c][0] for c in ("e_s1","e_s2","chi_s1","chi_s2"))
    assert e2 - c2*ast < e1 - c1*ast
    u, v = (frame[[f"dmu_s{r}_{a}" for a in "xyz"]].to_numpy()[0] for r in (1,2))
    cos = u@v/(np.linalg.norm(u)*np.linalg.norm(v))
    lam = (c1+c2-2*np.sqrt(c1*c2)*cos)*(ast-ao)
    assert detail["eng_s2"][0] == pytest.approx((e2-e1)-(c2-c1)*ast+lam)
    assert detail["sigma_s2"][0] == pytest.approx(np.sqrt(2*frame.kbT[0]*lam+.28**2))


def test_legacy_ensemble_and_nonradiative_sign(tmp_path):
    d = crossed_states().iloc[:1].copy()
    d["ensemble"] = "T1"
    d["geometry"] = 1
    d["osc_t2"] = .01
    d["osc_t3"] = .1
    f = tmp_path / "Ensemble_T1_.lx"
    old = d.drop(columns=[c for c in d if c.startswith("dmu_")])
    old.to_csv(f, index=False)
    m = Molecule(f)
    solvent = (3.,np.sqrt(2.))
    assert m.emission("T1", solvent).rate > 0
    for call in (lambda: m.rate("T1", solvent), lambda: m.absorption("T1", solvent),
                 lambda: m.ensemble("T1").emission(solvent, corrected=True)):
        with pytest.raises(ValueError, match="legacy_reorganization"):
            call()
    assert m.rate("T1", (2., np.sqrt(2.))).shape[0] == 4
    legacy = Molecule(f, legacy_reorganization=True).rate("T1", solvent)
    new, _ = analysis.rates("T1", solvent, d)
    def gap(table, label):
        return table.set_index("Transition").loc[label,"AvgDE+L(eV)"]
    assert gap(new, "T1~>S0") == pytest.approx(-gap(new, "T1->S0"))
    assert gap(legacy, "T1~>S0") == pytest.approx(gap(new, "T1->S0"))
    pd.testing.assert_frame_equal(m.emission("T1", solvent), analysis.rates("T1", solvent, d)[1])
