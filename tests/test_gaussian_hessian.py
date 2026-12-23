from pathlib import Path

import numpy as np
import pytest

from nemo import parser, tools


LOG = Path(__file__).parent / "tddft" / "freqs1.log"


def test_archive_modes_in_rotated_sampling_frame():
    path = str(LOG)
    geom, atoms = parser.pega_geom(path)
    mass = tools._sampling_atomic_masses(atoms, path)
    printed, reduced = parser.pega_freq(path)
    rotation = np.array([[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]])
    frame = geom @ rotation + 3
    w, mu, modes = tools._archive_modes(LOG.read_text(), frame, atoms, mass, printed)
    np.testing.assert_allclose(w, printed, rtol=1e-4)
    np.testing.assert_allclose(mu / parser.AMU, reduced / parser.AMU, rtol=1e-4)
    cart = modes.reshape(geom.size, -1)
    np.testing.assert_allclose(np.linalg.norm(cart, axis=0), 1)
    weighted = cart * np.repeat(np.sqrt(mass), 3)[:, None] / np.sqrt(mu / parser.AMU)
    np.testing.assert_allclose(weighted.T @ weighted, np.eye(len(w)), atol=1e-10)
    printed_modes = parser.pega_modosLP(geom, path).transpose(2, 0, 1) @ rotation
    signs = np.sign(np.sum(printed_modes * modes.transpose(2, 0, 1), axis=(1, 2)))
    np.testing.assert_allclose(modes * signs, printed_modes.transpose(1, 2, 0), atol=.0051)


def test_archive_rejects_mismatched_data():
    geom, atoms = parser.pega_geom(str(LOG))
    mass = tools._sampling_atomic_masses(atoms, str(LOG))
    printed, _ = parser.pega_freq(str(LOG))
    with pytest.raises(ValueError, match="frequencies"):
        tools._archive_modes(LOG.read_text(), geom, atoms, mass, printed * 2)
    geom[0, 0] += .1
    with pytest.raises(ValueError, match="geometry"):
        tools._archive_modes(LOG.read_text(), geom, atoms, mass, printed)


def test_printed_mode_fallback(tmp_path):
    log = tmp_path / "rounded.log"
    log.write_text(LOG.read_text().split("NImag=")[0])
    path = str(log)
    geom, atoms = parser.pega_geom(path)
    mass = tools._sampling_atomic_masses(atoms, path)
    with pytest.warns(RuntimeWarning, match="rounded"):
        _, _, modes = tools._sampling_modes(path, geom, atoms, mass,
                                            *parser.pega_freq(path), False)
    np.testing.assert_array_equal(modes, parser.pega_modosLP(geom, path))
