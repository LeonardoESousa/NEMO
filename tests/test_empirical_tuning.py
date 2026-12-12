import numpy as np
import pytest

import nemo.empirical as empirical
import nemo.tools


def test_fetch_next_omega_expands_then_refines():
    assert empirical.fetch_next_omega([150], [3.0], 20) == 170
    assert empirical.fetch_next_omega([150, 170], [3.0, 2.0], 20) == 190
    assert empirical.fetch_next_omega(
        [150, 170, 190], [3.0, 1.0, 2.0], 20
    ) == 180


def test_rodar_omega_reoptimizes_matched_state_at_same_omega(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    generated = []
    matches = iter([(1.25, 2), (0.50, 2)])
    optimized = iter([1, 2])

    def generate(template, rem, atoms, geometry, filename, **kwargs):
        generated.append((template, filename, kwargs))
        (tmp_path / filename).write_text(template)
        return filename

    def run(filename, *_):
        log = filename[:-3] + "log"
        (tmp_path / log).write_text("Q-Chem output")
        return log

    monkeypatch.setattr(empirical, "gera_file", generate)
    monkeypatch.setattr(empirical, "_run_input", run)
    monkeypatch.setattr(empirical, "_opt_endpoint", lambda _: object())
    monkeypatch.setattr(empirical, "_require_same_geometry", lambda *_: None)
    monkeypatch.setattr(empirical, "_same_state_root", lambda *_: next(optimized))
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom", lambda _: (np.ones((1, 3)), ["H"]))
    monkeypatch.setattr(empirical.nemo.tools, "susceptibility_check", lambda *_a, **_kw: next(matches))

    distance, root = empirical.rodar_omega(
        "fit.npy", ["H"], np.zeros((1, 3)), 4, 150, "batch.sh", "$rem\n$end"
    )
    assert (distance, root) == (0.50, 2)
    assert [row[2]["state"] for row in generated if row[0] == "state_tracking_opt"] == [1, 2]
    assert {row[2]["omega"] for row in generated} == {"150"}
    assert len({row[1] for row in generated}) == 4
    assert (tmp_path / "Logs/unaccepted-150-try-01/OPT-150-.log").is_file()
    assert (tmp_path / "Logs/td-150-sp-.log").is_file()


def test_rodar_omega_can_skip_optimization(monkeypatch):
    generated = []

    def fake_generate(template, rem, atoms, geometry, filename, **kwargs):
        generated.append(template)
        return filename

    monkeypatch.setattr(empirical, "gera_file", fake_generate)
    monkeypatch.setattr(
        empirical, "_run_input", lambda filename, batch, nproc: filename[:-3] + "log"
    )
    monkeypatch.setattr(empirical, "_archive", lambda *files: None)
    monkeypatch.setattr(
        empirical.nemo.tools,
        "susceptibility_check",
        lambda *args, **kwargs: (1.25, 1),
    )

    empirical.rodar_omega(
        "fit.npy",
        ["H"],
        np.zeros((1, 3)),
        4,
        150,
        "batch.sh",
        "$rem\n$end",
        relax=False,
    )

    assert generated == ["empirical"]


def test_initial_geometry_uses_twocalc_qchem_input_parser(monkeypatch):
    expected = (np.zeros((1, 3)), ["H"])
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom_qchem", lambda _: expected)

    assert empirical._starting_geometry("molecule.in", 150, []) == expected


def test_starting_state_defaults_to_s1(monkeypatch):
    assert empirical._starting_state("fit.npy", 150, []) == 1


def test_empirical_template_generates_vacuum_and_pcm_jobs(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    filename = empirical.gera_file(
        "empirical",
        "$rem\nmethod wb97x-d\nbasis def2-svp\n$end",
        ["H"],
        np.zeros((1, 3)),
        "test.com",
        omega="150",
        cm="0 1",
        num_ex=5,
        stat="3.0",
        optic="1.96",
    )

    contents = (tmp_path / filename).read_text(encoding="utf-8")
    assert contents.count("@@@") == 1
    assert "set_state_deriv" not in contents
    assert "StateSpecific           Perturb" in contents


def test_empirical_launcher_enables_optimization_by_default(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    answers = iter(["y", "8"])
    monkeypatch.setattr("builtins.input", lambda _: next(answers))

    def fake_fetch(description, extensions):
        return {
            "input": "molecule.in",
            "file with spec2epsilon fit data": "fit.npy",
            "batch script": "batch.sh",
        }[description]

    launched = []
    monkeypatch.setattr(nemo.tools, "fetch_file", fake_fetch)
    monkeypatch.setattr(
        nemo.tools.subprocess,
        "Popen",
        lambda command, **kwargs: launched.append((command, kwargs)),
    )

    nemo.tools.empirical_omega()

    assert launched[0][0] == [
        "empirical_tuning",
        "molecule.in",
        "8",
        "0.15",
        "0.02",
        "yes",
        "batch.sh",
        "fit.npy",
    ]


def test_restart_rescores_logs_with_current_selector(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "Logs").mkdir()
    (tmp_path / "omega.lx").write_text("150 0.10\n170 0.20\n")
    for omega in (150, 170):
        (tmp_path / "Logs" / f"td-{omega}-sp-.log").touch()
    checked = []

    def score(log, fit, tuning):
        checked.append((log, fit, tuning))
        return 2.0 + len(checked), 2

    monkeypatch.setattr(nemo.tools, "susceptibility_check", score)
    omegas, _ = empirical._load_restart()
    assert empirical._rescore_restart("fit.npy", omegas) == [3.0, 4.0]
    assert checked == [
        ("Logs/td-150-sp-.log", "fit.npy", 1),
        ("Logs/td-170-sp-.log", "fit.npy", 1),
    ]
    with pytest.raises(ValueError, match=r"td-190-sp"):
        empirical._rescore_restart("fit.npy", [190])


def test_relaxed_tuning_resumes_after_acceptable_first_point(tmp_path, monkeypatch):
    """Reuse the accepted point and continue until the local bracket is exhausted."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "Logs").mkdir()
    (tmp_path / "fit.npy").touch()
    (tmp_path / "omega.lx").write_text(
        "# w(10^3 bohr^-1)     M-distance\n150 0.1000\n"
        "# Done! Optimized value: 150\n"
    )
    for stem in ("OPT-150-", "td-150-sp-"):
        (tmp_path / "Logs" / f"{stem}.log").touch()
    monkeypatch.setattr(
        empirical.sys, "argv",
        ["empirical_tuning", "geom.in", "4", "0.150", "0.001", "yes", "batch.sh", "fit.npy"],
    )
    monkeypatch.setattr(empirical.nemo.parser, "busca_input", lambda _: ("", "", ""))
    monkeypatch.setattr(empirical, "_opt_endpoint", lambda _: None)
    monkeypatch.setattr(empirical, "_require_same_geometry", lambda *_: None)
    monkeypatch.setattr(empirical, "_same_state_root", lambda *_: 1)
    def geometry(log):
        assert log == "Logs/OPT-150-.log"
        return np.zeros((1, 3)), ["H"]

    checked = []
    def score(log, fit, tuning):
        checked.append((log, tuning))
        return 0.1, 1

    sampled = []
    def run(fit, atoms, geometry, nproc, omega, script, rem, state, relax):
        assert state == 1 and relax
        sampled.append(int(omega))
        return 0.2, 1

    monkeypatch.setattr(empirical.nemo.parser, "pega_geom", geometry)
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom_qchem", geometry)
    monkeypatch.setattr(empirical.nemo.tools, "susceptibility_check", score)
    monkeypatch.setattr(empirical, "rodar_omega", run)
    assert empirical.main() is None

    assert sampled == [151, 149]
    assert checked[0] == ("Logs/td-150-sp-.log", 1)
    assert checked[-1] == ("Logs/td-150-sp-.log", 2)
    assert empirical._load_restart()[0] == [149.0, 150.0, 151.0]
    assert "# Done! Optimized value: 150" in (tmp_path / "omega.lx").read_text()
    assert "Best verified sampled relaxed point" in (tmp_path / "omega_final.lx").read_text()
    assert "across ω was not certified" in (tmp_path / "omega_final.lx").read_text()



def _excitation(root, energy, strength, occ):
    return (
        f" Excited state   {root}: excitation energy (eV) = {energy:12.4f}\n"
        f"    Strength   : {strength:.6f}\n"
        f"    D( {occ:4d}) --> V(    1) amplitude = 0.9200\n"
    )


def test_endpoint_is_mapped_by_character_not_root_number(tmp_path):
    opt = tmp_path / "opt.log"
    sp = tmp_path / "sp.log"
    old = _excitation(2, 2.6, 0.25, 23)
    opt.write_text(old + " Stored State: 2\nOPTIMIZATION CONVERGED\n" + empirical._QCHEM_END)
    sp.write_text(
        _excitation(1, 2.6, 0.25, 23)
        + _excitation(2, 2.601, 0.25, 24)
        + empirical._QCHEM_END + "\n"
        + _excitation(2, 2.6, 0.25, 23)
        + empirical._QCHEM_END
    )
    assert empirical._same_state_root(empirical._opt_endpoint(opt), sp) == 1
    sp.write_text(
        _excitation(1, 2.6, 0.25, 23)
        + _excitation(2, 2.601, 0.25, 23)
        + empirical._QCHEM_END + "\n" + empirical._QCHEM_END
    )
    with pytest.raises(empirical.RelaxedTrialError, match="uniquely"):
        empirical._same_state_root(empirical._opt_endpoint(opt), sp)


@pytest.mark.parametrize("convergence,tracking,message", [
    ("Optimization reached max iterations", "", "did not converge"),
    ("OPTIMIZATION CONVERGED", "Characther changed, choosing by energy", "lost state tracking"),
])
def test_bad_optimizer_cannot_enter_relaxed_objective(tmp_path, convergence, tracking, message):
    p = tmp_path / "opt.log"
    p.write_text(_excitation(1, 2.5, 0.5, 23) + f"{tracking}\nStored State: 1\n{convergence}\n" + empirical._QCHEM_END)
    with pytest.raises(empirical.RelaxedTrialError, match=message):
        empirical._opt_endpoint(p)


def test_archive_replay_does_not_accept_other_states_geometry(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "Logs").mkdir()
    (tmp_path / "Logs/OPT-170-.log").touch()
    (tmp_path / "Logs/td-170-sp-.log").touch()
    monkeypatch.setattr(empirical, "_opt_endpoint", lambda _: None)
    monkeypatch.setattr(empirical, "_require_same_geometry", lambda *_: None)
    monkeypatch.setattr(empirical, "_same_state_root", lambda *_: 2)
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom_qchem", lambda _: (np.zeros((1, 3)), ["H"]))
    monkeypatch.setattr(empirical.nemo.tools, "susceptibility_check", lambda *_a, **_kw: (2.926, 1))
    with pytest.raises(empirical.RelaxedTrialError, match="matched S1, optimized S2"):
        empirical._rescore_restart("fit.npy", [170], relax=True)


def test_same_omega_state_cycle_stops_without_a_score(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    roots = iter([1, 2])
    winners = iter([(0.1, 2), (0.2, 1)])
    monkeypatch.setattr(empirical, "gera_file", lambda _t, _r, _a, _g, fn, **_kw: fn)
    monkeypatch.setattr(empirical, "_run_input", lambda fn, *_: fn[:-3] + "log")
    monkeypatch.setattr(empirical, "_opt_endpoint", lambda _: None)
    monkeypatch.setattr(empirical, "_require_same_geometry", lambda *_: None)
    monkeypatch.setattr(empirical, "_same_state_root", lambda *_: next(roots))
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom", lambda _: (np.ones((1, 3)), ["H"]))
    monkeypatch.setattr(empirical.nemo.tools, "susceptibility_check", lambda *_a, **_kw: next(winners))
    with pytest.raises(empirical.RelaxedTrialError, match="no self-consistent geometry"):
        empirical.rodar_omega("fit.npy", ["H"], np.zeros((1, 3)), 4, 170, "batch.sh", "")
    assert not (tmp_path / "Logs/td-170-sp-.log").exists()



def test_sp_must_be_on_the_optimized_geometry(monkeypatch):
    x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
    symbols = ["C", "N", "O", "H"]
    rot = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    y = x @ rot + np.array([3., 1., 2.])
    monkeypatch.setattr(empirical.nemo.parser, "pega_geom_qchem", lambda _: (y, symbols))
    empirical._require_same_geometry(x, symbols, "sp.log")
    y[-1, -1] += 0.01
    with pytest.raises(empirical.RelaxedTrialError, match="SP geometry differs"):
        empirical._require_same_geometry(x, symbols, "sp.log")
