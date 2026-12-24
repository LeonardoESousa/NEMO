"""Rotor invariants independent of particular electronic structure outputs."""
import numpy as np
from scipy.linalg import null_space
import pytest
from nemo import fc_input, fc_rotors, fc_methyl, fc, vibronic as vib


def ethane():
    xyz = [[0., 0., -.77], [0., 0., .77]]
    for sign, phase in [(-1, 0), (1, np.pi/3)]:
        for t in phase+2*np.pi*np.arange(3)/3:
            xyz.append([1.028*np.cos(t), 1.028*np.sin(t), sign*1.133])
    xyz = np.array(xyz)
    mass = np.array([12., 12.]+[1.]*6)
    return fc_input.Minimum(["C", "C"]+["H"]*6, xyz, mass,
                            np.linspace(.009, .35, 18), fc_input._basis(xyz, mass))


def test_coupled_matches_variance_and_preserves_cross_terms():
    m = ethane()
    bonds, n, a = fc_rotors.axes(m)
    assert bonds == [(0, 1)] and n[0] == 3
    kbt = .025
    result, _ = fc_rotors.coupled(m, kbt)
    r = m.modes.T @ result.modes
    h = (vib.SCALE*m.energy)**2
    g = (vib.SCALE*result.energy)**2
    assert np.min(g) > 0
    delta = (r*g) @ r.T-np.diag(h)
    assert np.linalg.norm(delta) > 1e-8
    np.testing.assert_allclose(delta @ null_space(a), 0, atol=1e-10)
    inertia = 1/np.sum(a**2)
    stiffness = 1/np.sum(a**2/h)
    target = fc_rotors.variance(inertia, stiffness, 3, kbt)
    variance = np.sum((a@r)**2/(2*vib.SCALE**2*result.energy*np.tanh(result.energy/(2*kbt))))
    assert variance == pytest.approx(target, rel=1e-7)


def test_degenerate_hessian():
    e = np.array([.02, .02, .08])
    a = np.eye(3)[:2]
    targets = np.array([.02, .03])
    g, r, _ = fc_rotors.match(e, a, targets, .025)
    np.testing.assert_allclose((a@r)**2 @ (1/(2*vib.SCALE**2*g*np.tanh(g/.05))), targets)


def test_explicit_methyl_and_sp_budget():
    m = ethane()
    b, x = fc_methyl.partition(m)
    assert len(b.energy) == 17
    j, k, _, angle = fc_methyl.transform(b, b, x, x, 0., 0.)
    np.testing.assert_allclose(angle, 0, atol=1e-10)
    np.testing.assert_allclose(k, 0)
    np.testing.assert_allclose(j.T@j, np.eye(17), atol=1e-10)
    x.values[x.groups[:, 0]] += .1
    _, y = fc_methyl.partition(m)
    with pytest.raises(ValueError, match="exceeds SP"):
        fc_methyl.transform(b, b, x, y, 0., 0.)


def test_identical_rotor_and_interference():
    times = np.arange(10)*.2
    waves, delta = fc_methyl._moments(2., 2., .1, .1, 0., .025, times, False, True)
    np.testing.assert_allclose(waves[0], 1., atol=1e-12)
    assert abs(delta) < 1e-10
    assert waves[4, 0].real > 0
    c = np.array([1.+2j, -.3j])
    g = np.array([[.4j], [.1]])
    first = {}
    f, ic, traces = vib.correlation(np.array([.1]), np.array([.08]), np.eye(1),
        [.06], .025, times, np.array([.01]), operators={"mu":(c,g)}, first=first)
    np.testing.assert_allclose(first["mu"][:,0], [c.conj(), c], atol=1e-12)
    assert first["ic"].shape == (2, len(times), 1)
    # First moments give the linear response to a constant operator offset.
    v = np.array([.1, .2j])
    _, _, changed = vib.correlation(np.array([.1]), np.array([.08]), np.eye(1),
        [.06], .025, times, operators={"mu":(c+v,g)})
    bra, ket = first["mu"]
    np.testing.assert_allclose(changed["mu"], traces["mu"]+bra@v+ket@v.conj()+f*np.vdot(v,v))


def test_invalid_options():
    with pytest.raises(ValueError, match="Rotor"):
        fc.build({}, model="cartesian", rotors="coupled")
    with pytest.raises(ValueError, match="Rotor"):
        fc.build({}, rotors="unknown")


@pytest.mark.parametrize("rotors", ["coupled", "methyl"])
def test_singlet_only_roundtrip(tmp_path, monkeypatch, rotors):
    """Run the full trace and LX writer with a methyl axis and no triplet."""
    import pandas as pd
    m = ethane()
    sp = tmp_path/"job.log"
    sp.write_text("Standard Nuclear Orientation (Angstroms)\n" + "".join(
        f"{i} {a} {x} {y} {z}\n" for i, (a, (x, y, z)) in
        enumerate(zip(m.atoms, m.xyz), 1)))
    monkeypatch.setattr(fc, "read_minimum", lambda _: m)
    monkeypatch.setattr(fc, "derivative_from_sp", lambda *_: np.arange(24).reshape(8, 3)*.001)
    monkeypatch.setattr(fc.analysis, "gather_data", lambda s, **kw: pd.DataFrame([dict(
        ensemble=s, kbT=kw["kbt"], gamma_s0=0., gamma_s1=0., chi_s1=.1, e_s1=2.)]))
    monkeypatch.setattr(fc.herzberg, "read", lambda *args: dict(
        mu=(np.array([.5]), np.full((1, len(args[1].energy)), .01))))
    paths = fc.build({s: ("freq", sp) for s in ["S0", "S1"]}, rotors=rotors,
                     references={"S0": -1., "S1": -1.}, ht=True,
                     directory=tmp_path, temperature=298, dt=.15, width=.08)
    stored = fc.storage.read_lx(paths["S1"]).attrs["fc"]
    assert set(stored) == {"S0"}
    pair = stored["S0"]
    assert pair["rotors"] == rotors and pair["rotor_count"] == 1
    assert pair["ic"][0].real > 0 and pair["ht_mu"][0].real > .25
    np.testing.assert_allclose(pair["corr"], 1., atol=1e-10)
