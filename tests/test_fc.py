import io
import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid
from nemo import fc, fc_fit, fc_input, analysis, vibronic as vib


def test_displaced_and_thermal_derivative():
    e = np.array([.15])
    t = np.arange(2400)*.15
    k = np.sqrt(2/e)/vib.SCALE
    f, _ = vib.correlation(e, e, np.eye(1), k, .001, t)
    z = np.exp(-1j*e*t/vib.HB)
    np.testing.assert_allclose(f, np.exp(z-1), atol=1e-12)
    x, y = vib.density({"dt": .15}, f, .015)
    assert trapezoid(y, x) == pytest.approx(1.)
    f, ic = vib.correlation(e, e, np.eye(1), 0*k, .1, t, np.ones(1))
    occ = 1/np.expm1(e/.1)
    np.testing.assert_allclose(f, 1, atol=1e-12)
    np.testing.assert_allclose(ic, ((occ+1)*z+occ/z)/2, atol=1e-12)


def test_rotated_unequal_oscillators_against_quadrature():
    from scipy.special import eval_hermite, factorial
    # Ground initial state and explicit final-state quanta in two dimensions.
    ei, ef = np.array([.15, .16]), np.array([.12, .17])
    j = np.array([[.8, .6], [-.6, .8]])
    k = np.array([.03, -.01])
    t = np.arange(20)*.4
    d = np.array([.25, -.1])
    c = np.array([.4+.2j])
    g = np.array([[.3, -.17j]])
    f, ic, traces = vib.correlation(ei, ef, j, k, .001, t, d, operators={"mu": (c, g)})
    a = j*np.sqrt(ef[:, None]/ei)
    u, w = np.polynomial.hermite.hermgauss(46)
    x = np.array(np.meshgrid(u, u)).reshape(2, -1)
    y = a@x + (k*vib.SCALE*np.sqrt(ef))[:, None]
    weights = (np.outer(w, w).ravel()*np.sqrt(np.linalg.det(a))/np.pi *
               np.exp(.5*np.sum(x*x-y*y, axis=0)))
    def basis(y):
        n = np.arange(20)[:, None]
        return eval_hermite(n, y)/np.sqrt(2.**n*factorial(n))
    for target, factor in [(f, 1.), (ic, -d@x), (traces["mu"], c+g[0]@x)]:
        amp = (basis(y[0])*weights*factor) @ basis(y[1]).T
        energies = np.add.outer(ef[0]*np.arange(20), ef[1]*np.arange(20))
        ref = (abs(amp)**2).ravel() @ np.exp(-1j*np.outer(energies, t)/vib.HB)
        np.testing.assert_allclose(target, ref, atol=1e-10)


def molecular_data(state):
    return pd.DataFrame([dict(geometry=1, ensemble=state, kbT=300*analysis.BOLTZ_EV, e_s1=2.1, e_t1=2.,
                              e_t2=2.2, chi_s1=.1, gamma_s1=.12, chi_t1=.05,
                              gamma_t1=.12, chi_t2=0., gamma_t2=.1, gamma_s0=.09,
                              dmu_s1_x=1., dmu_s1_y=0., dmu_s1_z=0.,
                              dmu_t1_x=0., dmu_t1_y=1., dmu_t1_z=0.,
                              osc_s1=.2, osce_s1=.2, osce_t1=1e-7, osce_t2=1e-7,
                              soc_s1_t1=.0001, soc_s1_t2=.0002,
                              soc_t1_s0=.0001, soc_t2_s0=.0001,
                              soc_t1_s1=.00012, soc_t2_s1=.0002)])


@pytest.mark.parametrize("model, ht", [("cartesian", False), ("zp", False), ("zp", True)])
def test_legacy_and_nemoview(tmp_path, monkeypatch, model, ht):
    inputs = {}
    for state, r in zip(["S0", "S1", "T1"], [.74, .89, .85]):
        sp = tmp_path / (state+".out")
        sp.write_text(f"""Standard Nuclear Orientation (Angstroms)
 1 H 0 0 0
 2 H 0 0 {r}
Total energy in the final basis set = -1.2
cis_triplets false
between states 0 and 1
with ETF
1 0 0 1
2 0 0 -1
Have a nice day
Have a nice day
""")
        freq = tmp_path / (state+".log")
        freq.write_text(f"""Standard orientation:
 1 1 0 0 0 0
 2 1 0 0 0 {r}
 ----
 Frequencies -- 2000.
 Atom AN X Y Z
 1 1 0 0 .71
 2 1 0 0 -.71
""")
        inputs[state] = freq, sp
    # Equal-curvature oscillators. Each excited surface has a minimum at
    # its own geometry and a positive relaxation in both directions.
    wells = {"S0": 0., "S1": .5, "T1": .35}

    def electronic(s, **kw):
        row = molecular_data(s)
        if model == "zp":
            for state, offset in [("S1", 2.1), ("T1", 2.)]:
                relaxation = .03 if s != "S0" else wells[state]
                row["e_"+state.lower()] = (offset - wells[s]
                    + (0. if state == s else relaxation))
        return row

    refs = {s: -1.2 + e/fc_input.HA for s, e in wells.items()} if model == "zp" else None
    monkeypatch.setattr(analysis, "gather_data", electronic)
    if ht:
        def operators(text, minimum, state, targets, *, retained=None):
            return dict(mu=(np.array([.5]), np.array([[.1]])),
                        isc=(np.array([.0002j]), np.array([[.0004j]])),
                        ground=(np.array([.0001]), np.array([[-.0001]])))
        monkeypatch.setattr(fc.herzberg, "read", operators)
    with pytest.warns(UserWarning):
        paths = fc.build(inputs, directory=tmp_path, dt=.2, width=.03, model=model, references=refs, ht=ht)
    s0, s, t = [analysis.Ensemble(io.BytesIO(p.read_bytes()), name='test') for p in paths.values()]
    forward = s.data.attrs["fc"]["T1"]
    reverse = t.data.attrs["fc"]["S1"]
    assert forward["model"] == model
    if model == "zp":
        assert forward["lambda_final"] == pytest.approx(.03)
        assert s.data.attrs["fc"]["S0"]["lambda_final"] == pytest.approx(.5)
        assert forward["e00"] == pytest.approx(-.1)
        kbt = s.data.kbT[0]
        for static, optical in [(0., 0.), (.5, .32)]:
            key = "ht_soc" if ht else "corr"
            kf = vib.resonance(forward, static, optical, kbt, key)[0]
            kr = vib.resonance(reverse, static, optical, kbt, key)[0]
            assert kr/kf == pytest.approx(np.exp(
                (forward["e00"] - static*forward["slope"])/kbt), rel=1e-7)
    else:
        assert "balance_shift" not in forward
    solvent = (3, 1.4)
    absorb, _ = s0.complete_abs(solvent)
    if ht:
        from scipy.constants import hbar, electron_volt
        expected = vib.resonance(forward, .5, .96/2.96, kbt, "ht_soc")[0]
        assert s.rate(solvent).iloc[1, 1] == pytest.approx(2*np.pi*electron_volt/hbar*expected, rel=1e-5)
        assert "ht_mu" in s0.data.attrs["fc"]["S1"]
        assert {"ht_mu", "ht_soc"} <= t.data.attrs["fc"]["S0"].keys()
    assert absorb.Total.max() > 0
    assert np.isclose(absorb.S1.sum(), absorb.Total.sum())
    for ensemble in (s, t):
        rates, spec, breakdown = ensemble.complete_emi(solvent)
        assert np.isfinite(rates.iloc[:, 1:].to_numpy()).all()
        assert sum(rates["Prob(%)"]) == pytest.approx(100.)
        assert rates.iloc[0, 1] == pytest.approx(trapezoid(spec.Diffrate, spec.Energy))
        assert np.allclose(spec.Diffrate, ensemble.emission(solvent).Diffrate)
        assert np.isclose(ensemble.emission(solvent, corrected=True).Diffrate.max(), 1)
        assert list(breakdown[rates.Transition].iloc[0]) == list(rates.iloc[:, 1])
        assert ensemble.emission(solvent, wavelength=True).Energy.is_monotonic_decreasing
    assert "S1~>S0" in s.rate(solvent).Transition.values
    assert s.rate(solvent).iloc[-1, 1] > 0
    old = analysis.Ensemble(io.BytesIO(electronic("S1").to_csv(index=False).encode()))
    assert old.data.attrs == {}
    assert s.rate(solvent).iloc[2, 1] == pytest.approx(old.rate(solvent).iloc[2, 1])
    assert not np.isclose(s.rate((1,1)).iloc[1, 1], s.rate(solvent).iloc[1, 1])
    before = s.rate(solvent)
    assert before.attrs["fc_transitions"]["S1~>T1"] == "S1~>T1"
    s.data["e_t2"] = 1.0
    after = s.rate(solvent)
    assert after.attrs["fc_transitions"]["S1~>T1"] == "S1~>T2"
    assert after.iloc[2, 1] == pytest.approx(before.iloc[1, 1])


def test_qchem_and_fchk(tmp_path):
    p = tmp_path/'h.out'
    p.write_text("""Standard Nuclear Orientation (Angstroms)
1 H 0 0 0
2 H 0 0 .74
----
Frequency: 3000
 X Y Z
 H 0 0 1
 H 0 0 -1
""")
    with pytest.warns(UserWarning):
        a = fc_input.read_minimum(p)
    assert a.energy[0] == pytest.approx(3000*fc_input.CM)
    hess = np.outer(a.modes[:, 0], a.modes[:, 0])*1.008*(a.energy[0]*vib.SCALE)**2
    hess *= (vib.BOHR*1e10)**2/fc_input.HA
    fchk = tmp_path/'h.fchk'
    fchk.write_text("""Atomic numbers I N= 2
1 1
Current cartesian coordinates R N= 6
0 0 0 0 0 1.4
Real atomic weights R N= 2
1.008 1.008
Cartesian Force Constants R N= 21
""" + ' '.join(map(str, hess[np.tril_indices(6)])))
    b = fc_input.read_minimum(fchk)
    np.testing.assert_allclose(a.energy, b.energy)
    p.write_text(p.read_text().replace('3000', '-12'))
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='imaginary'):
        fc_input.read_minimum(p)


def test_repository_logs():
    from pathlib import Path
    root = Path(__file__).parent / "tddft"
    # This Gaussian fixture has an archive Hessian. Rounded modes
    # should never reach the fallback projection.
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        m = fc_input.read_minimum(root / "freqs1.log")
    np.testing.assert_allclose(m.modes.T @ m.modes, np.eye(48), atol=1e-12)
    assert len(m.energy) == 48
    sp = root / "Geometries" / "Geometry-1-.log"
    text = sp.read_text()
    assert fc_input.reference(text)/fc_input.HA == pytest.approx(-385.3738389894)
    with pytest.raises(ValueError, match="coordinates differ"):
        fc_input.sp_rotation(text, m)
    m.atoms, m.xyz = fc_input.orientation(text.split("Have a nice day")[0])
    vector = fc_input.derivative_from_sp(text, m)
    np.testing.assert_allclose(vector[0], [.849866, .104880, .054336])
    for state in ("S0", "S1", "T1"):
        data = analysis.gather_data(state, save=False, filename=str(sp), kbt=.024)
        assert data.ensemble[0] == state and data.kbT[0] == .024


def test_menu(monkeypatch):
    from nemo import __main__ as cli
    monkeypatch.setattr(cli.nemo.tools, "check_for_updates", lambda *_: None)
    replies = iter(["10", "both", "0.fchk", "a", "1.log", "b", "", "none", "", "", "", "", ""])
    monkeypatch.setattr("builtins.input", lambda *args: next(replies))
    monkeypatch.setattr(fc, "reference", lambda _: -100.)
    monkeypatch.setattr(fc.Path, "read_text", lambda *_: "")
    calls = []
    monkeypatch.setattr(fc, "build", lambda *args, **kw: calls.append((args, kw)))
    cli.interface()
    assert calls[0][0] == ({"S0": ("0.fchk", "a"), "S1": ("1.log", "b")},
                           300., .015, .10, "both", None)
    assert calls[0][1]["model"] == "zp"


def test_eom_pcm_reference():
    from pathlib import Path
    sp = Path(__file__).parent / "eom-ccsd" / "Geometries" / "Geometry-1-.log"
    with pytest.warns(UserWarning, match="effective reference"):
        ref = fc_input.reference(sp.read_text())/fc_input.HA
    assert ref == pytest.approx(-384.58133324 + .00636642, abs=1e-8)
    assert analysis.gather_data("T1", False, str(sp), kbt=.025).e_t1[0] == pytest.approx(1.4142)


def test_two_ic_hdf(tmp_path):
    p = tmp_path / "old.lx"
    data = molecular_data("S1").drop(columns=["ensemble", "kbT"])
    data.to_hdf(p, key="ensemble", complevel=9)
    pd.DataFrame([dict(initial="S1", ensemble="S1", kbT=.026)]).to_hdf(
        p, key="scalars", complevel=9)
    with pytest.warns(UserWarning, match='two_ic'):
        old = analysis.Ensemble(io.BytesIO(p.read_bytes()))
    assert old.initial == "S1"
    assert old.rate((3, 1.4)).iloc[0, 1] > 0


def test_continuous_determinant():
    rng = np.random.default_rng(42)
    q = np.linalg.qr(rng.normal(size=(64, 64)))[0]
    z = np.exp(1j*rng.uniform(-.25, .25, 64))*.98
    b = q @ np.diag(np.tile([1, -1], 32)) @ q.T
    zb = z[:, None]*b
    actual = vib._trace_log(np.eye(64)-zb@zb)
    expected = np.log(1-np.linalg.eigvals(zb)**2).sum()
    assert actual == pytest.approx(expected, abs=1e-10)


def test_unresolved_tails():
    pair = dict(e00=-3., slope=0., chi=0., width=.03, dt=.15, corr=np.ones(1800))
    with pytest.warns(UserWarning, match='resolution'):
        value, _, _ = vib.resonance(pair, 0., 0., .026)
    assert value == 0.
    pair['e00'] = 0.
    assert vib.resonance(pair, 0., 0., .026)[0] == pytest.approx(1/(.03*np.sqrt(2*np.pi)))


def test_short_qchem_reference():
    text = " Total energy = -234.5\nHave a nice day\nHave a nice day"
    assert fc_input.reference(text) == pytest.approx(-234.5 * fc_input.HA)
    with pytest.raises(ValueError, match="vacuum"):
        fc_input.reference(text.split("Have")[0])


def test_reciprocal_rotation_and_relaxations():
    h, g = np.array([.01, .10, .18]), np.array([.012, .08, .20])
    j = np.array([[.9, .1, -.02], [-.3, .97, .04], [.01, .02, 1.1]])
    r, cost = fc_fit.rotation(h, g, j)
    np.testing.assert_allclose(r.T @ r, np.eye(3), atol=1e-12)
    reverse, reverse_cost = fc_fit.rotation(g, h, np.linalg.inv(j))
    np.testing.assert_allclose(reverse, r.T, atol=1e-6)
    assert cost == pytest.approx(reverse_cost)
    perm = [2, 0, 1]
    other, _ = fc_fit.rotation(h, g[perm], j[perm])
    np.testing.assert_allclose(other, r[perm], atol=1e-8)
    kb = np.array([.03, .04, -.01])
    k = fc_fit.displacement(h, g, r, np.linalg.solve(j, kb), kb, .24, .26)
    np.testing.assert_allclose(.5*np.linalg.norm(g*k*vib.SCALE)**2, .26)
    np.testing.assert_allclose(.5*np.linalg.norm(h*(-r.T@k)*vib.SCALE)**2, .24)
    with pytest.raises(ValueError, match="Incompatible"):
        fc_fit.displacement(h, h, np.eye(3), kb, kb, .1, .2)
    with pytest.raises(ValueError, match="Negative"):
        fc_fit.displacement(h, g, r, kb, kb, -.1, .2)


def test_torsion_wrap_and_no_torsions():
    graph = np.diag(np.ones(3), 1)
    _, diff = fc_fit._coordinates(graph + graph.T)
    wrapped = diff(np.array([4., np.pi-.01]), np.array([0., -np.pi+.01]))
    np.testing.assert_allclose(wrapped, [4., -.02])
    _, diff = fc_fit._coordinates(np.array([[0, 1], [1, 0]]))
    np.testing.assert_allclose(diff(np.array([5.]), np.array([1.])), [4.])


def test_internal_map_invariant_to_rigid_motion():
    from pathlib import Path
    a = fc_input.read_minimum(Path(__file__).parent / "tddft" / "freqs1.log")
    r = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    modes = (a.modes.T.reshape(-1, 3) @ r).reshape(len(a.energy), -1).T
    b = fc_input.Minimum(a.atoms, a.xyz @ r + 2, a.mass, a.energy, modes)
    j, k, cost = fc_fit.transform(a, b, 0., 0.)
    np.testing.assert_allclose(j, np.eye(len(a.energy)), atol=1e-8)
    np.testing.assert_array_equal(k, np.zeros_like(a.energy))
    assert cost < 1e-12


def test_balance_shift_includes_thermal_vibrational_partition():
    # Unequal frequencies give a nonzero vibrational entropy term.
    h, g = np.array([.035, .105]), np.array([.022, .145])
    j = np.array([[.8, .6], [-.6, .8]])
    k = np.array([.05, -.03])
    kbt, width, dt = .026, .012, .15
    time = np.arange(3300)*dt
    forward = vib.correlation(h, g, j, k, kbt, time)[0]
    reverse = vib.correlation(g, h, j.T, -j.T @ k, kbt, time)[0]
    params = dict(slope=0., chi=.08, dt=dt, width=width,
                  balance_shift=width**2/(2*kbt))
    kf = vib.resonance(dict(params, e00=-.12, corr=forward), .5, .3, kbt)[0]
    kr = vib.resonance(dict(params, e00=.12, corr=reverse), .5, .3, kbt)[0]
    partition = np.prod(np.expm1(-g/kbt)/np.expm1(-h/kbt))
    assert kr/kf == pytest.approx(partition*np.exp(-.12/kbt), rel=1e-8)
