from pathlib import Path
from itertools import combinations
import numpy as np
import pytest
from nemo import ht, fc_input, vibronic as vib, analysis


def test_thermal_sum_rule_and_condon_limit():
    ei, ef = np.array([.012, .16]), np.array([.13, .07])
    j = np.array([[.8, .6], [-.6, .8]])
    c = np.array([.4+.2j, -.4j])
    g = np.array([[.3, -.17j], [-.15j, .7]])
    kbt = .026
    fc, _, traces = vib.correlation(ei, ef, j, [.03, -.01], kbt, np.arange(10)*.4,
                                    operators={"mu": (c, g), "ref": (c, 0*g)})
    ref = np.vdot(c, c)
    np.testing.assert_allclose(traces["ref"], ref*fc)
    variance = .5/np.tanh(ei/(2*kbt))
    assert traces["mu"][0] == pytest.approx(ref + np.sum(abs(g)**2*variance))


def test_real_singlets_and_simulated_triplet_step():
    root = Path(__file__).parent / "tddft"
    m = fc_input.read_minimum(root / "freqs1.log")
    sp = root / "Geometries" / "Geometry-1-.log"
    text = sp.read_text()
    first = text.split("Have a nice day")[0]
    m.atoms, m.xyz = fc_input.orientation(first)
    mu, gradient = ht.read(text, m, "S1", {})["mu"]
    np.testing.assert_allclose(mu, [.117382, -.454661, .001471])
    assert np.linalg.norm(gradient) > 0
    with pytest.raises(ValueError, match="completed"):
        ht.read(text, m, "T1", {})
    data = ht.parser.parse_block(first)
    moments = ht._dipoles(first, data, "Triplet")

    def simulated(signs):
        lines = ["Standard Nuclear Orientation (Angstroms)"]
        for i, (atom, xyz) in enumerate(zip(m.atoms, m.xyz), 1):
            lines.append(f"{i} {atom} " + " ".join(map(str, xyz)))
        lines.append("TDDFT/TDA Excitation Energies")
        for i, e in enumerate(data["triplets"], 1):
            lines.extend([f"Excited state {i}: excitation energy (eV) = {e}",
                          "Multiplicity: Triplet", "Strength : 0"])
        lines.extend(["-"*60, "Transition Moments Between Triplet Excited States"])
        pairs = list(combinations(range(5), 2))
        for i, j in pairs:
            vector = moments[i, j]*signs[i]*signs[j]
            lines.append(f"{i+1} {j+1} " + " ".join(map(str, vector)) + " 0")
        for i, j in pairs:
            lines.extend([f"between states {i+1} and {j+1}", "CIS derivative coupling with ETF"])
            lines.extend(f"{a} {signs[i]*signs[j]*a*.01} 0 0" for a in range(1, len(m.mass)+1))
        return text + "\n".join(lines + ["Have a nice day"])

    full = simulated([1]*5)
    ops = ht.read(full, m, "T1", {"S0"})
    flipped = ht.read(simulated([-1, 1, -1, 1, 1]), m, "T1", {"S0"})
    for key in ("isc", "mu", "ground"):
        np.testing.assert_allclose(ops[key][1], flipped[key][1])
    row = analysis.gather_data("T1", save=False, filename=str(sp), kbt=.024).iloc[0]
    assert np.linalg.norm(ops["isc"][0]) == pytest.approx(row.soc_t1_s1, rel=.0001)
    osc = 2*row.e_t1/(3*fc_input.HA)*np.linalg.norm(ops["mu"][0])**2
    assert osc == pytest.approx(row.osce_t1, rel=.0001)
    with pytest.raises(ValueError, match="Missing Triplet"):
        ht.read(full.rsplit("between states 4 and 5", 1)[0]
                + "Have a nice day", m, "T1", {})


def test_refuse_ambiguous_signs():
    mu = np.ones((3, 3, 3))
    other = mu.copy()
    other[1, 2] *= -1
    with pytest.raises(ValueError, match="Inconsistent"):
        ht._phases(mu, other)
    with pytest.raises(ValueError, match="Cannot align"):
        ht._phases(mu*0, mu*0)


def test_phosphorescence_product_rule():
    """Differentiate the actual perturbative sum under two root rotations."""
    from scipy.linalg import expm
    rng = np.random.default_rng(92)
    def matrix(n):
        a = rng.normal(size=(n, n, 3))
        b = rng.normal(size=(n, n))
        return a+a.transpose(1, 0, 2), b-b.T
    s, ds = matrix(4)
    t, dt = matrix(2)
    h = rng.normal(size=(4, 2, 3)) + 1j*rng.normal(size=(4, 2, 3))
    es, et = np.array([2.4, 3., 4.]), np.array([2., 2.8])
    def rotate(x, v, left, right):
        return np.einsum("mi,mja,jn->ina", expm(x*left), v, expm(x*right))
    def moment(x):
        a = rotate(x, s, ds, ds)[0]
        b = rotate(x, t, dt, dt)[:, 0]
        c = rotate(x, h, ds, dt)
        return (a.T@(c[:, 0]/(et[0]-np.r_[0., es])[:, None])
                - b.T@(c[0]/et[:, None])).ravel()
    ds, dt = ds[..., None], dt[..., None]
    value, grad = ht._phosph(es, et, s, t, h, ht._gradient(s, ds, ds),
                             ht._gradient(t, dt, dt), ht._gradient(h, ds, dt))
    ds, dt = ds[..., 0], dt[..., 0]
    np.testing.assert_allclose(value, moment(0))
    np.testing.assert_allclose(grad[:, 0], (moment(1e-6)-moment(-1e-6))/2e-6, atol=1e-8)


def test_mixed_phosph_derivative_near_crossing():
    """Compare with displaced, subspace-aligned eigenvectors at fixed gaps."""
    from nemo import soc
    rng = np.random.default_rng(42)
    es, et = [2.00001, 3.], [2., 3.5]
    def symmetric(n):
        a = rng.normal(size=(n, n, 3))
        return a+a.swapaxes(0, 1)

    s, t = symmetric(3), symmetric(2)
    ds, dt = symmetric(3), symmetric(2)
    h, dh = [1e-3*(rng.normal(size=(3, 2, 3))+1j*rng.normal(size=(3, 2, 3)))
             for _ in range(2)]
    val, grad = ht._mixed_phosph(es, et, s, t, h, ds[..., None], dt[..., None], dh[..., None])
    _, ref = soc.solve(es, et, h)

    def displaced(x):
        _, u = soc.solve(es, et, h+x*dh)
        for block in (slice(0, 1), slice(3, 6)):
            left, _, right = np.linalg.svd(u[:, block].conj().T @ ref[:, block])
            u[:, block] = u[:, block] @ left @ right
        mu = soc.dipole_matrix(s+x*ds, t+x*dt)
        return np.einsum("i,ija,jk->ak", u[:, 0].conj(), mu, u[:, 3:6]).ravel()

    np.testing.assert_allclose(val, displaced(0), atol=1e-13)
    step = 1e-5
    np.testing.assert_allclose(grad[:, 0], (displaced(step)-displaced(-step))/(2*step), atol=2e-7)


def test_mixed_phosph_exact_resonance():
    s = np.zeros((2, 2, 3))
    s[0, 1, 0] = s[1, 0, 0] = 1.
    t = np.zeros((1, 1, 3))
    h = np.zeros((2, 1, 3), complex)
    h[1, 0, 0] = .001j
    val, grad = ht._mixed_phosph([2.], [2.], s, t, h, s[..., None], t[..., None], h[..., None])
    assert np.vdot(val, val).real == pytest.approx(.5)
    np.testing.assert_allclose(grad[:, 0], val, atol=1e-12)
