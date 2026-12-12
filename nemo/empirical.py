#!/usr/bin/env python3
"""Empirical omega tuning against a spec2epsilon fit."""

import os
import re
import shutil
import sys
from contextlib import redirect_stdout

import numpy as np

import nemo.parser
import nemo.tools


DEFAULT_NUM_ROOTS = 5


# The relaxed path uses Q-Chem's state-following output. A normal job exit
# alone does not guarantee a stationary point or retention of the state.
_QCHEM_END = "Thank you very much for using Q-Chem"
_STORED = re.compile(r"Stored State:\s*(\d+)")
_EXCITATION = re.compile(
    r"(?m)^\s*Excited state\s+(\d+): excitation energy \(eV\)\s*=\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+))"
)
_STRENGTH = re.compile(r"Strength\s*:\s*([-+\d.eE]+)")
_AMPLITUDE = re.compile(
    r"([DS])\(\s*(\d+)\)\s*-->\s*V\(\s*(\d+)\)\s*"
    r"amplitude\s*=\s*([-+\d.eE]+)"
)


class RelaxedTrialError(ValueError):
    """The relaxed objective cannot be assigned safely for this trial."""


def _fingerprints(section):
    """Read the printed Q-Chem energies, strengths and CI occupations."""
    hits = list(_EXCITATION.finditer(section))
    for i, hit in enumerate(hits):
        block = section[hit.end():hits[i + 1].start() if i + 1 < len(hits) else len(section)]
        strength = _STRENGTH.search(block)
        amplitudes = {
            (spin, occ, virt): float(value)
            for spin, occ, virt, value in _AMPLITUDE.findall(block)
        }
        if strength and amplitudes:
            yield int(hit[1]), float(hit[2]), float(strength[1]), amplitudes


def _read_qchem(path, legs):
    with open(path, encoding="utf-8", errors="replace") as handle:
        log = handle.read()
    if log.count(_QCHEM_END) != legs or re.search(
        r"Q-Chem fatal error|SCF failed to converge", log, re.I
    ):
        raise RelaxedTrialError(f"{path}: missing a successful Q-Chem termination.")
    return log


def _opt_endpoint(path):
    log = _read_qchem(path, 1)
    if "OPTIMIZATION CONVERGED" not in log:
        raise RelaxedTrialError(f"{path}: the geometry optimization did not converge.")
    if re.search(r"choosing by energy", log, re.I):
        raise RelaxedTrialError(f"{path}: Q-Chem lost state tracking.")
    roots = list(_STORED.finditer(log))
    if not roots:
        raise RelaxedTrialError(f"{path}: no Q-Chem tracked-root record.")
    last = roots[-1]
    prior_end = roots[-2].end() if len(roots) > 1 else 0
    endpoint = next(
        (row for row in _fingerprints(log[prior_end:last.start()])
         if row[0] == int(last[1])), None
    )
    if endpoint is None or endpoint[1] <= 0:
        raise RelaxedTrialError(f"{path}: no positive excitation for the tracked endpoint.")
    return endpoint



def _require_same_geometry(geometry, atoms, filename):
    # NEMO hands Q-Chem the last optimized coordinates. Logs can be rotated
    # or translated between subjobs, so align in the original atom order.
    other, other_atoms = nemo.parser.pega_geom_qchem(str(filename))
    x, y = np.asarray(geometry, dtype=float), np.asarray(other, dtype=float)
    if (
        list(atoms) != list(other_atoms) or x.shape != y.shape or x.ndim != 2
        or x.shape[1] != 3 or len(x) == 0
        or not np.isfinite(x).all() or not np.isfinite(y).all()
    ):
        raise RelaxedTrialError(f"{filename}: atoms or coordinates differ from the optimization.")
    x, y = x - x.mean(axis=0), y - y.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    u[:, -1] *= np.linalg.det(u @ vt)
    if np.max(np.linalg.norm(x @ u @ vt - y, axis=1)) > 1e-5:
        raise RelaxedTrialError(f"{filename}: SP geometry differs from the optimization.")


def _same_state_root(endpoint, filename):
    # This is a conservative consistency check at the SAME geometry, not
    # a wavefunction overlap across geometries or across different omegas.
    # Absolute coefficients are invariant to individual MO phases.
    def overlap(a, b):
        norm = sum(x*x for x in a.values()) * sum(x*x for x in b.values())
        return sum(abs(x * b.get(k, 0.0)) for k, x in a.items()) / np.sqrt(norm) if norm else 0.0

    _, energy, strength, amplitudes = endpoint
    log = _read_qchem(filename, 2).split(_QCHEM_END, 1)[0]
    roots = [
        root
        for root, e, f, a in _fingerprints(log)
        if e > 0 and abs(e - energy) <= 0.012
        and abs(f - strength) <= max(0.005, 0.10 * strength)
        and overlap(amplitudes, a) >= 0.90
    ]
    if len(roots) != 1:
        raise RelaxedTrialError(
            f"{filename}: cannot uniquely identify the optimized state in the vacuum SP."
        )
    return roots[0]


def _rejected_folder(omega_label, attempt):
    return os.path.join("Logs", f"unaccepted-{omega_label}-try-{attempt:02d}")


def _archive_rejected(files, omega_label, attempt):
    folder = _rejected_folder(omega_label, attempt)
    os.makedirs(folder)
    for filename in files:
        if os.path.exists(filename):
            shutil.move(filename, os.path.join(folder, filename))


def _archive_accepted_relaxed(files, canonical):
    os.makedirs("Logs", exist_ok=True)
    for path, name in zip(files, canonical, strict=True):
        if os.path.exists(os.path.join("Logs", name)):
            raise RelaxedTrialError(f"Refusing to overwrite archived output {name}.")
    for path, name in zip(files, canonical, strict=True):
        shutil.move(path, os.path.join("Logs", name))


def gera_file(template, rem, atoms, geometry, filename, **kwargs):
    """Create a Q-Chem input using one of NEMO's packaged templates."""
    template_text = nemo.tools.load_template(template)
    header = template_text.format(
        basic=nemo.tools.extract_basic_rem(rem.lower().strip()),
        **kwargs,
    )
    header, bottom = header.split("#GGG#")
    nemo.tools.write_input(atoms, geometry, header, bottom, filename)
    return filename


def _run_input(filename, batch_file, nproc):
    watcher = nemo.tools.Watcher(".", key=filename)
    watcher.run(batch_file, nproc, 1)
    watcher.hold_watch()
    log_file = filename[:-3] + "log"
    if not os.path.isfile(log_file):
        nemo.parser.fatal_error(f"Calculation failed: {log_file} was not found.")
    return log_file


def _archive(*files):
    os.makedirs("Logs", exist_ok=True)
    for filename in files:
        shutil.move(filename, os.path.join("Logs", filename))


def rodar_omega(
    fit,
    atoms,
    geometry,
    nproc,
    omega,
    batch_file,
    rem,
    state=1,
    relax=True,
):
    """Evaluate one omega with a geometry consistent with its matched state."""
    omega_label = f"{omega:03.0f}"
    files = []
    attempted = set()
    canonical_opt = f"OPT-{omega_label}-.com"
    canonical_sp = f"td-{omega_label}-sp-.com"
    canonical = [canonical_opt, canonical_opt[:-3] + "log",
                 canonical_sp, canonical_sp[:-3] + "log"]
    for attempt in range(1, DEFAULT_NUM_ROOTS + 1):
        files.clear()
        evaluation_input = canonical_sp
        if relax:
            if state in attempted or not 1 <= state <= DEFAULT_NUM_ROOTS:
                raise RelaxedTrialError(
                    f"ω={omega_label}: no self-consistent geometry/state assignment "
                    f"(targets already tried: {sorted(attempted)}, next root: {state})."
                )
            attempted.add(state)
            tag = "" if attempt == 1 else f"try{attempt:02d}-s{state}-"
            optimization_input = f"OPT-{omega_label}-{tag}.com"
            evaluation_input = f"td-{omega_label}-sp-{tag}.com"
            if os.path.exists(_rejected_folder(omega_label, attempt)):
                raise RelaxedTrialError(
                    f"ω={omega_label}: an earlier attempt is archived; inspect it "
                    "before opening another trial with the same identifiers."
                )
            for name in {canonical_opt, canonical_sp, optimization_input, evaluation_input}:
                for f in (name, name[:-3] + "log"):
                    if os.path.exists(f) or os.path.exists(os.path.join("Logs", f)):
                        raise RelaxedTrialError(
                            f"ω={omega_label}: preserved output {f} exists. "
                            "Inspect or archive the incomplete trial before retrying."
                        )
            files.extend([optimization_input, optimization_input[:-3] + "log"])
            try:
                gera_file(
                    "state_tracking_opt", rem, atoms, geometry, optimization_input,
                    omega=omega_label, cm="0 1", state=state,
                    num_ex=min(DEFAULT_NUM_ROOTS, state + 2),
                )
                optimization_log = _run_input(optimization_input, batch_file, nproc)
                endpoint = _opt_endpoint(optimization_log)
                geometry, atoms = nemo.parser.pega_geom(optimization_log)
            except RelaxedTrialError:
                _archive_rejected(files, omega_label, attempt)
                raise

        evaluation_input = gera_file(
            "empirical", rem, atoms, geometry, evaluation_input,
            omega=omega_label, cm="0 1", num_ex=max(DEFAULT_NUM_ROOTS, state + 2),
            stat="3.0", optic="1.96",
        )
        evaluation_log = _run_input(evaluation_input, batch_file, nproc)
        files.extend([evaluation_input, evaluation_log])
        try:
            if relax:
                optimized_root = _same_state_root(endpoint, evaluation_log)
                _require_same_geometry(geometry, atoms, evaluation_log)
            distance, final_state = nemo.tools.susceptibility_check(
                evaluation_log, fit=fit, tuning=1
            )
            if not np.isfinite(distance):
                raise RelaxedTrialError(f"ω={omega_label}: invalid M-distance.")
        except RelaxedTrialError:
            if relax:
                _archive_rejected(files, omega_label, attempt)
            raise
        if not relax:
            _archive(*files)
            return distance, final_state
        if final_state == optimized_root:
            _archive_accepted_relaxed(files, canonical)
            return distance, final_state

        _archive_rejected(files, omega_label, attempt)
        print(
            f"ω={omega_label}: NEMO matched S{final_state} on the S{optimized_root} "
            f"endpoint; trying S{final_state} at the same ω before ranking this point.",
            flush=True,
        )
        state = final_state
    raise RelaxedTrialError(f"ω={omega_label}: no self-consistent state within trial limit.")


def write_tolog(omegas, distances, message):
    """Write a restartable, human-readable tuning table."""
    ordered = sorted(zip(omegas, distances))
    with open("omega.lx", "w", encoding="utf-8") as output:
        output.write(f"{'# w(10^3 bohr^-1)':<22}{'M-distance':<12}\n")
        for omega, distance in ordered:
            output.write(f"{omega:<22.0f}{distance:<12.4f}\n")
        best_omega, _ = min(ordered, key=lambda pair: pair[1])
        output.write(f"\n{message} {best_omega:3.0f}\n")


def fetch_next_omega(
    omegas, distances, initial_step, omega_min=0, omega_max=500
):
    """Continue outward around the best point, then bisect its bracket."""
    if len(omegas) != len(distances):
        raise ValueError("omegas and distances must have the same length.")
    if not omegas:
        raise ValueError("At least one omega value is required.")
    if initial_step <= 0:
        raise ValueError("initial_step must be positive.")

    sampled = {}
    for omega, distance in zip(omegas, distances):
        omega = int(round(omega))
        distance = float(distance)
        if not np.isfinite(distance):
            raise ValueError(f"Invalid Mahalanobis distance at omega {omega}.")
        sampled[omega] = min(distance, sampled.get(omega, np.inf))

    x = np.array(sorted(sampled), dtype=int)
    values = np.array([sampled[value] for value in x], dtype=float)
    evaluated = set(x.tolist())
    best_index = int(np.argmin(values))

    def valid(candidate):
        return omega_min <= candidate <= omega_max and candidate not in evaluated

    def midpoint(left, right):
        if right - left <= 1:
            return None
        center = int(round(0.5 * (left + right)))
        for offset in range(right - left):
            for candidate in (center - offset, center + offset):
                if left < candidate < right and valid(candidate):
                    return candidate
        return None

    if len(x) == 1:
        step = max(1, int(round(initial_step)))
        for candidate in (min(omega_max, x[0] + step), max(omega_min, x[0] - step)):
            if valid(int(candidate)):
                return int(candidate)
        return None

    if best_index == 0:
        spacing = max(1, int(x[1] - x[0]))
        candidate = max(omega_min, int(x[0] - spacing))
        return candidate if valid(candidate) else midpoint(int(x[0]), int(x[1]))

    if best_index == len(x) - 1:
        spacing = max(1, int(x[-1] - x[-2]))
        candidate = min(omega_max, int(x[-1] + spacing))
        return candidate if valid(candidate) else midpoint(int(x[-2]), int(x[-1]))

    left, best, right = map(
        int, (x[best_index - 1], x[best_index], x[best_index + 1])
    )
    candidates = []
    for neighbor, candidate in (
        (best_index - 1, midpoint(left, best)),
        (best_index + 1, midpoint(best, right)),
    ):
        if candidate is not None:
            candidates.append(
                (abs(int(x[neighbor]) - best), values[neighbor], candidate)
            )
    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[0], item[1]))
    return candidates[0][2]


def _load_restart():
    try:
        data = np.loadtxt("omega.lx", dtype=float)
    except FileNotFoundError:
        return [], []
    except ValueError as error:
        raise ValueError(
            "Could not read omega.lx; its numerical tuning table is malformed."
        ) from error
    if data.size == 0:
        return [], []
    if data.ndim == 1:
        data = data.reshape(1, -1)
    if data.shape[1] < 2:
        raise ValueError("omega.lx must contain omega and distance columns.")
    return data[:, 0].tolist(), data[:, 1].tolist()


def _rescore_restart(fit, sampled_omegas, relax=False):
    """Reuse completed Q-Chem outputs, not the scores in an older omega.lx."""
    distances = []
    for omega in sampled_omegas:
        log_file = f"Logs/td-{omega:03.0f}-sp-.log"
        if not os.path.isfile(log_file):
            raise ValueError(
                f"Cannot rescore omega.lx: {log_file} is missing. Restore the "
                "archived single-point log or start in a fresh directory."
            )
        distance, state = nemo.tools.susceptibility_check(log_file, fit=fit, tuning=1)
        if relax:
            opt_log = f"Logs/OPT-{omega:03.0f}-.log"
            if not os.path.isfile(opt_log):
                raise RelaxedTrialError(f"Cannot validate {omega:03.0f}: missing {opt_log}.")
            root = _same_state_root(_opt_endpoint(opt_log), log_file)
            geometry, atoms = nemo.parser.pega_geom_qchem(opt_log)
            _require_same_geometry(geometry, atoms, log_file)
            if root != state:
                raise RelaxedTrialError(
                    f"Cannot reuse ω={omega:03.0f}: matched S{state}, optimized S{root}."
                )
        distances.append(float(distance))
    return distances


def _starting_geometry(geomlog, omega, sampled_omegas, relax=True):
    """Use the closest completed optimization, as in the standard tuner."""
    if relax and sampled_omegas:
        closest = min(sampled_omegas, key=lambda value: abs(value - omega))
        closest_log = f"Logs/OPT-{closest:03.0f}-.log"
        if os.path.isfile(closest_log):
            return nemo.parser.pega_geom(closest_log)
    # twocalc's generic dispatcher identifies Q-Chem from its output banner;
    # a raw .in file therefore needs the Q-Chem parser explicitly.
    return nemo.parser.pega_geom_qchem(geomlog)


def _starting_state(fit, omega, sampled_omegas):
    """Use S1 initially, then continue from the closest evaluated omega."""
    if sampled_omegas:
        closest = min(sampled_omegas, key=lambda value: abs(value - omega))
        closest_log = f"Logs/td-{closest:03.0f}-sp-.log"
        if os.path.isfile(closest_log):
            _, state = nemo.tools.susceptibility_check(
                closest_log, fit=fit, tuning=1
            )
            return state
    return 1


def main():
    if len(sys.argv) != 8:
        nemo.parser.fatal_error(
            "Usage: empirical_tuning INPUT NPROC OMEGA STEP RELAX "
            "BATCH_SCRIPT FIT.npy"
        )
    geomlog, nproc, omega, step, relax, script, fit = sys.argv[1:]
    relax = relax.lower() == "yes"
    try:
        nproc = int(nproc)
        omega = float(omega) * 1000
        step = float(step) * 1000
    except ValueError:
        nemo.parser.fatal_error("nproc, omega, and step must be numbers. Goodbye!")
    if nproc < 1 or step <= 0:
        nemo.parser.fatal_error("nproc and step must be positive.")
    if not os.path.isfile(fit):
        nemo.parser.fatal_error(f"Fit file not found: {fit}")

    rem, _, extra = nemo.parser.busca_input(geomlog)
    rem += extra + "\n"
    try:
        omegas, _ = _load_restart()
        distances = _rescore_restart(fit, omegas, relax=relax)
    except ValueError as error:
        if relax:
            raise SystemExit(f"Cannot resume relaxed tuning: {error}") from None
        nemo.parser.fatal_error(str(error))

    for _ in range(100):
        matches = [i for i, value in enumerate(omegas) if np.isclose(value, omega)]
        if not matches:
            geometry, atoms = _starting_geometry(
                geomlog, omega, omegas, relax=relax
            )
            state = _starting_state(fit, omega, omegas)
            try:
                distance, _ = rodar_omega(
                    fit,
                    atoms,
                    geometry,
                    nproc,
                    omega,
                    script,
                    rem,
                    state=state,
                    relax=relax,
                )
            except RelaxedTrialError as error:
                raise SystemExit(f"Relaxed tuning stopped at ω={omega:03.0f}: {error}") from None
            omegas.append(float(omega))
            distances.append(float(distance))

        ordered = sorted(zip(omegas, distances))
        omegas = [pair[0] for pair in ordered]
        distances = [pair[1] for pair in ordered]
        write_tolog(omegas, distances, "# Best value so far:")
        next_omega = fetch_next_omega(omegas, distances, step)
        if next_omega is None:
            break
        omega = next_omega

    else:
        if relax:
            raise SystemExit(
                "Relaxed tuning reached the trial limit without resolving the sampled ω bracket. "
                "See the provisional history in omega.lx."
            )

    if not distances:
        nemo.parser.fatal_error("No successful omega calculations were obtained.")
    best_index = int(np.argmin(distances))
    best_omega = omegas[best_index]
    if relax and not min(omegas) < best_omega < max(omegas):
        raise SystemExit("The best relaxed ω is at the search edge, not bracketed.")
    # Keep the existing machine-readable marker for workflow consumers.
    # A sampled bracket is not automatic certification of branch continuity.
    write_tolog(omegas, distances, "# Done! Optimized value:")
    best_log = f"Logs/td-{best_omega:03.0f}-sp-.log"
    with open("omega_final.lx", "w", encoding="utf-8") as output:
        if relax:
            output.write(
                "# Best verified sampled relaxed point. State and geometry were checked "
                "within each trial; state/geometry continuity across ω was not certified.\n"
            )
        with redirect_stdout(output):
            nemo.tools.susceptibility_check(best_log, fit=fit, tuning=2)


if __name__ == "__main__":
    sys.exit(main())
