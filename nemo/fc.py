"""Option 10: generate self-contained FC ensembles at one temperature."""
from pathlib import Path
import re
import numpy as np
from . import analysis, storage, vibronic as vib
from .fc_input import HA, read_minimum, reference, sp_rotation, derivative_from_sp


def endpoint(frame, state):
    row = frame.iloc[0]
    suffix = state.lower()
    return row['gamma_'+suffix] + row.get('chi_'+suffix, 0.)


def pair_data(a, b, frames, minima, totals, dt, width):
    """Signed vacuum E00 and difference in equilibrium solvation coefficients."""
    x = frames[a].iloc[0]
    y = frames[b].iloc[0]
    gap = (totals[b] - totals[a] + y.get('e_'+b.lower(), 0.) - x.get('e_'+a.lower(), 0.)
           + .5*(minima[b].energy.sum()-minima[a].energy.sum()))
    pair = dict(e00=gap, slope=endpoint(frames[b], b)-endpoint(frames[a], a),
                dt=dt, width=width)
    if a == "S0":
        pair["chi"] = y['chi_'+b.lower()]
    else:
        # Both endpoint estimates are evaluated in their own SP frame.
        def relative(row):
            def direction(s):
                return [row.get(f'dmu_{s}_{axis}', np.nan) for axis in 'xyz']
            return float(analysis.pair_reorganization(
                row.chi_s1, row.chi_t1, direction("s1"), direction("t1"), 0., 1.))
        pair["chi"] = (relative(x)+relative(y))/2
        pair["soc2"] = (x.soc_s1_t1**2 + y.soc_t1_s1**2)/2
    if not np.all(np.isfinite(list(pair.values()))) or pair["chi"] < 0:
        raise ValueError(f"Invalid SP parameters for {a}/{b}")
    return pair


def build(inputs, temperature=300., width=.015, dt=.15, correction="both",
          nac="auto", directory=".", prefix="FC", references=None):
    """inputs maps S0, S1 and/or T1 to (frequency, SP). width is residual sigma in eV."""
    if len(inputs) < 2 or not set(inputs) <= {"S0", "S1", "T1"}:
        raise ValueError("Supply at least two of S0, S1 and T1")
    if not all(np.isfinite(v) and v > 0 for v in (temperature, width, dt)):
        raise ValueError("Temperature, linewidth and time step must be positive and finite")
    paths = {s: Path(directory)/f"{prefix}_{s}_.lx" for s in inputs}
    for path in paths.values():
        if path.exists():
            raise FileExistsError(f"{path} exists. Choose a new prefix")
    kbt = analysis.BOLTZ_EV*temperature
    times = np.arange(int(np.ceil(8*vib.HB/(width*dt)))+1)*dt
    minima, frames, totals = {}, {}, {}
    pairs = {s: {} for s in inputs}
    derivative = None
    methods = set()
    settings = {}
    for state, (freq, sp) in inputs.items():
        minimum = minima[state] = read_minimum(freq)
        text = Path(sp).read_text()
        r = sp_rotation(text, minimum)
        first = text.split('Have a nice day')[0]
        methods.add(('Solving for EOMEE-CCSD' in first,
                     bool(re.search(r'^\s*solvent_method\s*=?\s*pcm', first, re.I | re.M))))
        for key, value in re.findall(r"^\s*(method|exchange|basis|omega|correlation)\s*=?\s+([^\s!]+)",
                                     text.split("Have a nice day")[0].lower(), re.M):
            if settings.setdefault(key, value) != value:
                raise ValueError(f"Inconsistent SP {key} at {state}")
        totals[state] = (references[state]*HA if references and state in references
                         else reference(text))
        frame = analysis.gather_data(state, save=False, filename=str(Path(sp).resolve()),
                                     correction=correction, kbt=kbt)
        if state != "S0" and "e_"+state.lower() not in frame:
            raise ValueError(f"{state} is missing from {sp}")
        frames[state] = frame
        if state == 'S1' and 'S0' in inputs and nac:
            vector = (derivative_from_sp(text, minimum) if nac == 'auto'
                      else np.loadtxt(nac, ndmin=2) @ r)
            if vector is None:
                print("No S0/S1 ETF derivative coupling found. IC omitted.")
            else:
                if vector.shape != minimum.xyz.shape or not np.isfinite(vector).all():
                    raise ValueError("Expected one finite x y z NAC row per atom in SP orientation")
                derivative = vib.derivative_coefficients(minimum, vector)
    if len(methods) != 1:
        raise ValueError("Use the same SP method for all minima")
    for a, b in [('S0', 'S1'), ('S0', 'T1'), ('S1', 'T1')]:
        if a not in inputs or b not in inputs:
            continue
        base = pair_data(a, b, frames, minima, totals, dt, width)
        if abs(base["e00"]) > np.pi*vib.HB/dt:
            raise ValueError("0-0 energy exceeds Fourier grid. Check references or reduce dt")
        j, k = vib.transform(minima[a], minima[b])
        for i, f in [(a, b), (b, a)]:
            if (i, f) == ('S0', 'T1'):
                continue
            print(f"{i} to {f}: {len(times)} correlation points", flush=True)
            pair = base.copy()
            if i == b:
                pair.update(e00=-base["e00"], slope=-base["slope"])
                j, k = j.T, -j.T @ k
            fc, ic = vib.correlation(minima[i].energy, minima[f].energy, j, k, kbt, times,
                                     derivative if (i, f) == ('S1', 'S0') else None)
            pair["corr"] = fc
            if ic is not None:
                pair["ic"] = ic
            for values in (fc, ic):
                if values is not None:
                    vib.density(pair, values, width)
            pairs[i][f] = pair
    for state, path in paths.items():
        storage.write_fc(path, frames[state], pairs[state])
        print(f"Saved {path}")
    return paths


def menu(correction):
    inputs, references = {}, {}
    print("Use matched SP methods and atom ordering. S1 and T1 refer to vacuum root 1.")
    for state in ("S0", "S1", "T1"):
        freq = input(f"{state} frequency (.fchk/.chk or Gaussian/Q-Chem log, blank skips): ").strip()
        if not freq:
            continue
        sp = input(f"{state} NEMO SP log: ").strip()
        inputs[state] = freq, sp
        try:
            print(f"Ground reference (effective for PCM EOM): {reference(Path(sp).read_text())/HA:.10f} Hartree")
        except ValueError as exc:
            print(exc)
            references[state] = float(input("Verified vacuum ground total (CCSD for EOM), Hartree: "))
    nac = None
    if {"S0", "S1"} <= inputs.keys():
        nac = input("IC: S1 SP ETF [auto], vector file in bohr^-1, or none: ").strip() or "auto"
        if nac.lower() == 'none':
            nac = None
    temperature = float(input("Temperature in K [300]: ") or 300)
    width = float(input("Residual Gaussian sigma in eV [0.015]: ") or .015)
    dt = float(input("Time step in fs [0.15]: ") or .15)
    prefix = input("File prefix [FC]: ").strip() or "FC"
    return build(inputs, temperature, width, dt, correction, nac, prefix=prefix,
                 references=references)
