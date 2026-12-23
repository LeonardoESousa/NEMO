import numpy as np
import pytest
from scipy.constants import physical_constants as pc

from nemo import tools, qchem_hessian


def matrix_text(h, triangular=False):
    lines = []
    for j in (0, 3):
        lines.append(" ".join(str(k+1) for k in range(j, j+3)))
        for i in range(j if triangular else 0, 6):
            end = min(i+1, j+3) if triangular else j+3
            lines.append(f"{i+1} " + " ".join(f"{x:.14E}" for x in h[i, j:end]))
    return "\n".join(lines)


def tensor_text(h):
    lines = ["FINAL TENSOR RESULT:", "Order 2, Size 6", "Atom X Y Z"]
    for i, row in enumerate(h):
        prefix = str(i//3+1) + " " if i % 3 == 0 else ""
        lines.extend([prefix + "Order 1, Size 6", "Atom X Y Z"])
        for j in (0, 3):
            lines.append(f"{j//3+1} " + " ".join(map(str, row[j:j+3].tolist())))
    return "\n".join(lines)


@pytest.mark.parametrize("kind", ["tensor", "final", "weighted", "projected"])
def test_qchem_frequency_sources(tmp_path, kind):
    log = tmp_path / "freq.out"
    xyz = np.array([[0., 0., 0.], [1., 0., 0.]])
    mass = np.array([1.00783, 18.9984])
    direction = np.array([1., 0., 0., -1., 0., 0.])
    force = .3 * np.outer(direction, direction)
    if kind == "tensor":
        data = "Final Hessian.\n" + matrix_text(force * 2) + "\n" + tensor_text(force)
    elif kind == "final":
        data = "Final Hessian.\n" + matrix_text(force)
    else:
        roots = np.repeat(np.sqrt(mass), 3)
        h = force / np.outer(roots, roots)
        data = "Mass-Weighted Hessian Matrix\n"
        if kind == "projected":
            h /= qchem_hessian.mass_scales()[1]
            data = "Projected Mass Weighted Hessian\n"
        data += matrix_text(h, triangular=kind == "projected")
    log.write_text("Q-Chem\n" + data + "\nAtom 1 Element H Has Mass 1.00783\n"
                   "Atom 2 Element F Has Mass 18.9984\n")
    atoms = ["H", "F"]
    np.testing.assert_array_equal(tools._sampling_atomic_masses(atoms, log), mass)
    omega = np.sqrt(.3 * pc["Hartree energy"][0] * np.sum(1/mass) /
                    tools.nemo.parser.AMU) / pc["Bohr radius"][0]
    args = (str(log), xyz, atoms, mass)
    w, mu, modes = tools._sampling_modes(*args, np.array([omega]), None, False)
    np.testing.assert_allclose(w, [omega])
    np.testing.assert_allclose(np.linalg.norm(modes), 1)
    np.testing.assert_allclose(modes[0, 0] / modes[1, 0], -mass[1]/mass[0])
    with pytest.raises(ValueError, match="disagrees"):
        tools._sampling_modes(*args, np.array([omega * 1.1]), None, False)


def test_qchem_fallback_and_invalid_matrix(tmp_path, monkeypatch):
    log = tmp_path / "freq.out"
    log.write_text("Q-Chem\nRunning Job 1 of 2\nFinal Hessian.\n" +
                   matrix_text(np.eye(6)) + "\nRunning Job 2 of 2\nTDDFT-Hessian time:")
    monkeypatch.setattr(tools.nemo.parser, "pega_modos", lambda *_: "rounded")
    with pytest.warns(RuntimeWarning, match="VIBMAN_PRINT"):
        assert tools._sampling_modes(str(log), None, [], np.ones(2), None, None, False)[2] == "rounded"
    with pytest.raises(ValueError, match="Incomplete"):
        qchem_hessian.read_force("Final Hessian.\n1 2 3\n1 0 1 2", np.ones(2))
