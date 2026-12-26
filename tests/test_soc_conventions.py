"""One-electron TDA SOCs from distorted CH2S, def2-SVP, omega=136."""
import numpy as np
import pytest
from nemo import parser


# Independent contraction of the checkpoint amplitudes with Breit-Pauli
# integrals, in order ms=0,+1,-1. Dipoles fix the relative singlet phases.
GROUND = np.array([-9.278871j, -6.092526+156.263928j, 6.092526+156.263928j])
EXCITED = np.array([-.178613j, .121111-.190563j, -.121111-.190563j])


@pytest.mark.parametrize("release", ["5.2.2", "5.3.1", "5.4.2", "6.0.2",
                                     "6.2.0", "6.3.0", "6.4.0"])
def test_coherent_soc(release, tmp_path, monkeypatch):
    # Use one common precision and scale for both output formats.
    old = release.startswith("5.")
    rows = (("0 + 9.278871i", "-6.092526 + (-156.263928i)", "-6.092526 - (-156.263928i)"),
            ("0 + -0.178613i", "(0.121111) + (0.190563i)", "-(0.121111) + (0.190563i)")) if old else (
            ("0 - 9.278871i", "-6.092526 + 156.263928i", "6.092526 + 156.263928i"),
            ("0 + 0.178613i", "-0.121111 + 0.190563i", "0.121111 + 0.190563i"))
    block = f"Q-Chem {release} for Intel\ncalc_soc true\nTDDFT/TDA Excitation Energies\n"
    for state, values in zip(("singlet ground", "S1"), rows):
        for ms, value in zip((0, 1, -1), values):
            label = 1 if state == "singlet ground" and ms == -1 else ms
            block += (f"SOC between the {state} state and excited triplet states (ms={ms}):\n"
                      f"T1(ms={label}) {value} cm-1\n")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "Geometries").mkdir()
    (tmp_path / "Geometries" / "job").write_text(block + "Have a nice day\n")
    convention = parser._soc_convention(block)
    assert convention == (5 if old else 6)
    for ms in (0, 1, -1):
        for ground, target in [(True, GROUND), (False, EXCITED)]:
            raw = (parser.soc_s0("job", str(ms)).conj() if ground
                   else parser.soc_t1("job", str(ms), 0))
            value = parser._align_soc(raw, convention, ms, ground)
            np.testing.assert_allclose(value, target[ms]*.00012398)
            np.testing.assert_allclose(abs(raw), abs(value))

    # Synthetic dipoles and gaps ensure that both paths interfere.
    moment = parser.moment("job", [3.], [2.], 0., np.array([[0., 0., 0.], [1., 0., 0.]]),
                           np.array([[1., 0., 0.]]), 0, convention)
    expected = np.linalg.norm((GROUND/2+EXCITED)*.00012398*8.4783533e-30)**2
    assert moment == pytest.approx(expected, rel=1e-10, abs=0)


def test_unverified_outputs_preserve_original_convention():
    block = "Q-Chem 6.3.0 for Intel\ncalc_soc true\nTDDFT/TDA Excitation Energies"
    for text in (block.replace("6.3.0", "7.0.0"), block.replace("true", "2"),
                 block.replace("TDDFT/TDA", "TDDFT")):
        assert parser._soc_convention(text) is None
        assert parser._align_soc(1+2j, None, -1, True) == 1+2j


def test_ht_legacy_rows():
    from nemo import ht
    block = "Q-Chem 5.3.1 for Intel\ncalc_soc true\nTDDFT/TDA Excitation Energies\n"
    for ms, value in [(0, "0 + 9.278871i"), (1, "-6.092526 + (-156.263928i)"),
                      (-1, "-6.092526 - (-156.263928i)")]:
        block += (f"SOC between the singlet ground state and excited triplet states (ms={ms}):\n"
                  f"T1(ms={ms}) {value} cm-1\n")
    np.testing.assert_allclose(ht._soc(block, 1, 1)[0, 0], GROUND*ht.CM)
